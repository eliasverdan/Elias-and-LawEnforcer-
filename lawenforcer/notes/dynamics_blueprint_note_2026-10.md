# The dynamics blueprint: one no-go, every hypothesis a door (14 October 2026)

*Written at the request of the session that started this one. On 14 Oct the author set the goal of starting a new
dynamics framework. The agreed first step is to turn the record's failures into one explicit no-go statement with
every hypothesis listed, so that each hypothesis marks a door a new framework must go through. The companion file
`SPEC.md` records the outer-theory specification (K1–K4, J1–J9, R1–R5). An independent referee report is in
`working/referee.txt`; this version applies it, and §7 gives the dispositions.*

*This is a read-only synthesis of the record. Nothing was computed or pre-registered; every result is cited to the
place where the record proves or tests it. The few steps added here are marked [I]. Nothing here edits a paper, canon/,
START_HERE.md or PAPERS.md. First committed in 2f035ec (15 Oct). The wording stays at the record's level: the statements concern
the constructions and routes tested, not nature.*

*29 Oct: the author closed the search for the dynamics. §9 records why, the entry test for a framework not yet named,
and what stays open.*

Labels:
- **[R]** record: file and section, or a restatement label.
- **[L]** literature, as checked by the record entry cited. Nothing was re-read for this note.
- **[I]** inference made here.

Strength of each result:
- **THEOREM**: proved in the record.
- **LEMMA, UNREFEREED**: proved in a record survey, not yet refereed.
- **COMPUTED**: exact algebra, an exact check, or a frozen test.
- **PATTERN**: true of the routes tested; not a theorem.

Naming. To avoid clashes with labels elsewhere in the record:
- the parts of the no-go are **NG-G1–NG-G6**, **NG-V1–NG-V5** and **NG-M1–NG-M2**;
- the three targets are **Tg** (gauge fields), **Tv** (vacuum) and **Tm** (magnitudes);
- external labels carry a prefix: K2N-G1–G4 (the K2 screen's group theory), KS-G4 (the Krein-sector result G4),
  ASA-T1–T45 and ASA-A1–A13 (the 13 Oct survey's rows), and A2W-H1–H5 and A2W-V1–V5 (the 22 Sep "no natural
  alignment" no-go).

Aliases (paths from the repo root):
- RS = `restatement_paper/restatement.tex` (cited by label);
- SR = `spectral_route_2026-09/`;
- BS = `SR/notes/brainstorm_dynamics_2026-09-28/BRAINSTORM.md`;
- OPT = `SR/notes/dynamics_options_2026-10-13/OPTIONS.md`, with ASA, BY14 and CGB its `working/A_spectral_action.txt`,
  `working/B_y14.txt` and `working/C_gauge_bundle.txt`;
- LN = `SR/notes/lorentzian_naturality_2026-10-12/NOTE.md`;
- KE = `SR/notes/e_series_2026-10/NOTE.md`;
- GBM = `SR/notes/gauge_bundle_mechanisms_2026-10-14/NOTE.md`;
- K2N = `SR/notes/k2_uv_screen_2026-10-11/NOTE.md`;
- MR = `SR/notes/minimal_rep_2026-10/NOTE.md`;
- SOL = `SR/notes/soldering_2026-10/NOTE.md`;
- TOP = `SR/notes/topology_2026-09-25/TOPOLOGY_AND_BEYOND.md`;
- MI = `SR/notes/missing_ingredients_2026-09-22/`, with A2W, P1, P2, P3 and KG its `working/A2_walls.md`,
  `working/P1_ncg.md`, `working/P2_qft.md`, `working/P3_structure.md` and `working/K_krein_graph.md`;
- TD = `SR/notes/time_direction_scoping_2026-10-12/NOTE.md`;
- ST = `SR/notes/signature_transition_2026-10-13/NOTE.md`;
- QGB = `SR/notes/qg_boundary_scoping_2026-10-10/NOTE.md`;
- ODS = `SR/notes/outside_dynamics_2026-09-30/SCOPING.md`;
- HLSL = `SR/notes/hls_scoping_2026-09-28/loopholes.txt`;
- PBM = `SR/RESULTS_2026-09-27_planck_boundary_map.md`.

## 0. In brief

1. **The no-go (§1.4).** Keep the kinematic layer: the λ = −½ fibre, the Pati–Salam type, one 16 per family, KO-6,
   left–right parity and the spin–Pati–Salam global form. Then, under the hypotheses listed in §1.3:
   - no Pati–Salam connection with healthy propagating kinetic terms comes from the metric, from the fibre, from giving
     the fibre's group dynamics, or from K(E10);
   - the Standard Model vacuum orbit is not a stable minimum of a spectral functional; topology that keeps the Higgs
     does not separate its charge bit; and a functional of the fibre's geometry alone supplies no majorant, complex
     structure or Majorana line;
   - the magnitudes that one fermion trace fixes are excluded by the top-quark mass.

   Each part is labelled THEOREM, LEMMA, COMPUTED or PATTERN as the record supports it. The corollary of §1.4 draws a
   logical "must" only from the THEOREM parts; for the others it records an expectation from the cases tested.
2. **Little in it is new (§1.5).** The record has every part. It also has the method: the 22 Sep "no natural
   alignment" no-go (A2W F4) already lists five hypotheses for the vacuum wall and the five violations a supplier
   must make. New here: the same method extended to the gauge fields and the magnitudes, with the global-form filter
   of `SPEC.md` alongside; one table with a status for every door; and the pattern of §4 stated as one observation.
3. **The doors (§3).** Passing a part of the no-go needs at least one of its hypotheses dropped. That is necessary,
   not sufficient, since a route can be covered by several parts. The door table has 30 rows: the 27 hypotheses, with
   H3 split into three sub-doors, and "door 0", a framework that uses none of the routes formalised. Of the 30:
   - 14 are closed: 3 by a theorem or by losing the kinematic layer itself, 3 by data, 8 by tests or recorded
     arguments;
   - 7 are open only as declared input (model building), and 2 are open but derive nothing from the bundle;
   - 7 are untested or unclear, door 0 included (§3.2).

   *15 Oct: H22† has moved from untested to model building, so the counts are now 14, 8 + 2 and 6 (§3.1, §8).
   15 Oct (H9): H9 is now closed by a theorem, so the 14 closed are 4 by a theorem, 3 by data and 7 by tests or
   recorded arguments.*
   *16 Oct (door 0): causal fermion systems are CLOSED (tested) (`../door0_cfs_2026-10-16/NOTE.md`). Every named door-0 candidate is
   now closed, blocked or OPEN-GENERIC, so door 0 is OPEN-GENERIC (frameworks not yet named are untested), and the
   counts are 14, 8 + 3 and 5.*
   *16 Oct result (door H8), propagated 20 Oct: H8's first way is CLOSED (theorem) for scalar matter and OPEN-GENERIC
   for the fermion residue (`../door_h8_unitary_reps_2026-10/NOTE.md`, refereed). Its row is split into three
   sub-doors, as H3's was, so the table has 32 rows and the counts are 15, 8 + 4 and 5 (§3.1).*
   *24 Oct (door H3, 20 Oct, refereed): H3's non-local rules are CLOSED (data), given 𝒦
   (`../door_h3_nonlocal_2026-10/NOTE.md`), so the counts are 16, 8 + 4 and 4.*
   *28 Oct (obstruction audit, `../obstruction_audit_2026-10-28/NOTE.md` §0 item 3, refereed): H8's majorant reduction
   is MODEL-BUILDING (its own text says "closed as a source of numbers", §2.3), and H14 is CLOSED (theorem), since the
   partner-slope lemma was refereed on 25 Oct. The counts are closed 15 (theorem 6, data 4, tested 5), 9 + 4 and 4.
   Whether H8's scalar sub-door stays closed is the author's call: it closes on §3.2 item 5's naturalness criterion,
   which the record does not apply to the separated reading (if dropped: closed 14, 9 + 5 and 4).* *31 Oct (`../untested_corners_2026-10-31/NOTE.md` §6, refereed): H14′ moves to CLOSED (theorem) and H17 to CLOSED (tested); the counts are closed 17 (theorem 7, data 4, tested 6), 8 + 4 and 3 (if §3.2 item 5's criterion is dropped: closed 16, 8 + 5 and 3).* *3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice): H4 moves to CLOSED (data), and H7's row splits into H7a, CLOSED (theorem), and H7b, MODEL-BUILDING; the counts are closed 19 (theorem 8, data 5, tested 6), 9 + 4 and 1, out of 33 rows (if §3.2 item 5's criterion is dropped: closed 18, 9 + 5 and 1).* *9 Nov (`../h10_scoping_2026-11-09/NOTE.md`, refereed): H10 moves to CLOSED (theorem), for the vacuum bit η; as a dynamics it is door 0. The counts are closed 20 (theorem 9, data 5, tested 6), 9 + 4 and 0 (if §3.2 item 5's criterion is dropped: closed 19, 9 + 5 and 0).*

   The two open questions that matter most physically:
   - a reason for the sign that selects the product orbit, from a bosonic term the fermions do not induce (H13; RS
     open problem (b); every instance so far is declared);
   - a principle that selects a global sector without minimising an energy (H22†; untested on 14 Oct. *Screened 14–15
     Oct: no principle among seven classes selects W_B, and energetics does not either; §8.*)
4. **The pattern (§4) [I].** What the record has found that bears on the dynamics, beyond the kinematics themselves,
   is global, discrete, signature-specific or set at a boundary:
   - the global consequences of the ℤ₂ gluing;
   - the W_B holonomy sector;
   - the Euclidean evasion of the naturality theorem (BPST);
   - boundary data and Planck-scale criticality;
   - discrete selections (the soldering's (6,4) sector; the one-bit vacuum datum).

   No local, continuous, Lorentzian mechanism tested has derived a number or the vacuum datum. The one healthy,
   bundle-specific field theory found, the soldering, is local and Lorentzian, but what it supplies is a discrete
   selection. Caveats: nothing on the list selects the vacuum, none of it lowers the input count, and the pattern
   describes the routes tested, not every construction.
5. **What it asks of a new framework (§5) [I].** It must name, for each target, the hypothesis it drops. On the
   record's evidence it must also supply at least one of:
   - a reason for the orbit-selecting sign;
   - a non-energetic selection of a sector;
   - a redundancy that removes matter's negative-norm components without losing the Higgs mechanism.

   And it must carry strict K2 (`SPEC.md`).

## 1. The no-go

### 1.1 What is kept: the kinematic layer 𝒦

All [R], restatement labels:
- **𝒦1.** A Lorentzian four-manifold (X, g). On the fibre's tangent space V = Sym²(T*ₓX) the DeWitt form is G₋½, the
  unique form, up to scale, that gives the pure-gauge planes of light-like waves zero norm and the graviton
  polarisations positive norm (`thm:gauge`). Its inertia is (6,4) (`prop:inertia`).
- **𝒦2.** The frame algebra so(V, G₋½) ≅ so(6,4), with maximal compact k = su(4) ⊕ su(2)_L ⊕ su(2)_R
  (`prop:compact`). A gauge algebra that acts unitarily on the spinors lies in k up to conjugation (`prop:unitary`).
- **𝒦3.** The Cl(6,4) module with the family 16 = {γ_F = +1} = (4,2,1) ⊕ (4̄,1,2) (`prop:sixteen`), its hypercharges
  (`prop:hypercharge`), and spacetime parity acting as left–right parity (`prop:parity`).
- **𝒦4.** The finite algebra of the spectral Pati–Salam model under the premises of `thm:reconstruction`, KO dimension
  six, and the per-family menu Sym²(16) = 10 ⊕ 126. "No 120" is a one-family rule; at N_f = 3 the Dirac channels carry
  general complex family matrices (`SR/notes/flavour_scoping_2026-10-10/NOTE.md`).
- **𝒦5.** The Lorentzian composition (J₋, γ_F), with Majorana–Weyl fermions (`prop:lorentzian`).
- **𝒦6.** The global form G_F = (Spin(1,3) × G_PS)/⟨(−1, c)⟩, c = exp(3πi(B−L)) (`prop:spinps`), and its admissible
  fields (`prop:spinps-fields`).

The vacuum datum D5 (`ass:vacuum`; `thm:commutant`; `cor:onebit`) is not in 𝒦. It is one of the targets.

### 1.2 What a dynamics is asked to supply

- **Tg (gauge fields).** A Pati–Salam connection with healthy, propagating kinetic terms (nonzero linear field strength
  around Minkowski space), with the graviton Pati–Salam-neutral. (SPEC J1.)
- **Tv (vacuum).** The Standard Model vacuum orbit as a stable minimum of the dynamics, not imposed as a constraint or
  a declared sector, with a light up-type doublet.
  - The orbit is that of the product lines, with commutant 24, against the Schmidt-rank-two lines, with commutant 13
    (`thm:commutant`): this is D5.
  - A point on the orbit needs no selection, since gauge-equivalent points are physically equivalent.
  - (SPEC J3.)
- **Tm (magnitudes).** Couplings and scales as outputs that agree with the data (M_t, M_h, the gauge couplings, and
  m_R ≈ 4.5 × 10¹³ GeV from the parity matching). (SPEC J4.)
  *28 Oct: m_R ≈ 4.5 × 10¹³ GeV is the one-step value. With SU(4) broken at M_C > m_R the data allow a line down to
  ~2 × 10⁶ GeV (SPEC J2's 28 Oct note; obstruction audit §2).*

### 1.3 The hypotheses

Pattern-grade hypotheses, which enter only PATTERN parts of the statement, are marked †.

**Standing premises.**
- **H0a (health).** No ghosts and no tachyons among the propagating modes around the vacuum, and the gauge algebra acts
  unitarily on the fermions.
- **H0b (Lorentz invariance).** The dynamics and its vacuum are Lorentz-invariant: no preferred frame, observer field
  or foliation.

**The gauge fields (target Tg).**
- **H1 (Lorentzian base).** g is Lorentzian, the dimension is four (n ≥ 3 suffices for NG-G1), and 1 + 4λ ≠ 0.
- **H2 (compact type).** The gauge algebra carries a positive-definite invariant inner product (compact semisimple ⊕
  abelian). For Pati–Salam, H0a forces this (`prop:unitary`).
- **H3 (metric naturality).** The bundle and its connection are assigned to every oriented, time-oriented Lorentzian
  metric, the flat one included, by a rule that is functorial under isometric open embeddings preserving orientation
  and time orientation. The rule uses the metric alone: no Killing field, observer, foliation, boundary datum or
  matter field. Functoriality under open embeddings makes the rule local: the connection at x depends only on the germ
  of g at x.
- **H4 (regularity), two clauses.**
  - (a) The rule has finite jet order and depends smoothly on the jets, or it is frame-associated (LN class B) and
    differentiable at the flat metric.
  - (b) The structure group has finitely many components, or the lifted isometries act continuously.
  - LN Theorem A needs only (b); Theorems C and D need (a).
- **H5 (propagation).** Every Pati–Salam factor has propagating gauge bosons with nonzero linear field strength around
  Minkowski space.
- **H6 (fibre action).** Pati–Salam acts linearly on the metric's own fibre V, commuting with the Lorentz image
  ρ_V(so(1,3)), whether or not it preserves G_λ.
- **H7 (the spin-two no-go premises used in `cor:separate`).**
  - Interactions of massless spin-two fields are local, Poincaré-invariant and of at most two derivatives, with a
    ghost-free Pauli–Fierz free limit (BDGH).
  - A massless particle of helicity above ½ could carry a charge only with a Lorentz-covariant conserved current
    (Weinberg–Witten).
  - Internal symmetries of a Lorentz-invariant scattering matrix commute with the Lorentz group (Coleman–Mandula).
- **H8 (finite multiplets).** Finitely many fields carry a non-trivial representation of so(6,4), or of a non-compact
  simple subalgebra of it, and their kinetic form is invariant under it.
- **H9 (no redundancy).** No gauge symmetry or constraint removes the components on which that kinetic form is
  negative.
- **H10 (K(E10)).** The family lies in a finite-dimensional complex representation of K_θ(E10), θ a sign-type
  involution (the (6,4)-twisted one in particular), in which level zero acts spinorially through the frame algebra and
  the fibre chirality is, up to a factor, the spin lift Ω of −1 ∈ SO₀(6,4). Only the defining relations of
  K_θ(E10) are used.
- **H11† (isometry gauge fields).** The connection comes from isometries of an internal space (Kaluza–Klein), at tree
  level, with g ≈ 0.5 at the compactification scale.
- **H12† (composite connection).** The Pati–Salam vectors are the hidden-local-symmetry connection of the majorant
  sigma model, with kinetic terms induced by matter loops.

**The vacuum (target Tv).**
- **H13 (one additive trace).** The vacuum shape is decided by a functional V = Σₖ g(mₖ) of the eigenvalues mₖ of MM†
  for the finite Majorana block: the spectral action Tr f(D²/Λ²), or any gauge-invariant sector weighting of it. It
  has no positive double trace, no constraint, and no bosonic term that the fermions do not induce.
- **H14 (same trace, gauge kinetic terms).** The same trace induces the gauge kinetic terms, so its π_f is their form
  factor (`lem:formfactor`). The lock part of NG-V1 uses it.
- **H14′ (same trace, gravity and radius).** The trace's Einstein–Hilbert coefficient f₂ is positive (attractive
  gravity), and the vacuum radius is a stationary point of the same trace. The partner-slope part of NG-V1 uses it, in
  place of H14.
- **H15 (the lock's setting).**
  - Flat Euclidean ℝ⁴, or one of the three extensions in `rem:lockscope`.
  - Constant finite fields; the bidoublet switched off (φ = 0).
  - One family, one Dirac-type sector.
  - An admissible cutoff (defined before `lem:formfactor`).
  - Field strength at quadratic order in the symmetric phase.
- **H16 (fixed finite datum).** The CCvS Pati–Salam triple with one 16 per family and the crossed composite Majorana
  block. No fermions are added.
- **H17 (perturbative, U(8)-invariant).** Quantum corrections are loops, and every interaction apart from the gauge
  couplings is U(8)-invariant.
- **H18 (physical hierarchy).** The Dirac masses lie far below the Majorana scale (v/w ~ 10⁻¹²).
- **H19 (topology that keeps the Standard Model).** Any extra global datum is a flat Pati–Salam connection (any π₁), a
  constant abelian flux on an internal surface, or a canonical orbifold parity U = uJuJ⁻¹. Its image centralises
  SU(3) × SU(2)_L and keeps a Higgs (1,2,2) zero mode.
- **H20 (physical outside phases).** A boundary is the interface to a physical outside phase: a self-adjoint mass term,
  odd under γ_F, taken large. Boundary terms are suppressed by the area relative to the bulk.
- **H21 (the fibre's geometry alone).** The vacuum functional is built from the fibre's own geometry, with nothing
  chosen: g, G_λ, the fibre's curvature and its Clifford module. So it is invariant under the fibre's isometry group,
  which acts transitively: GL⁺(4) on the fibre, with isotropy SO₀(1,3), and SO(6,4) on the majorants of a tangent
  space.
- **H22† (selection by energy).** A holonomy sector is chosen by its vacuum energy (Hosotani, Casimir).

**The magnitudes (target Tm).**
- **H23 (one trace for all bosonic terms).** Every bosonic kinetic and potential term comes from one fermion trace at
  order a₄ (the compositeness conditions at the cutoff).
- **H24† (Planck-type boundary).** Boundary conditions at a Planck-type scale with vanishing quartics (criticality or
  asymptotic safety), in the record's field contents.

### 1.4 The statement

> **No-go (dynamics on the metric-bundle kinematics).** Keep 𝒦.
>
> **(G) Gauge fields.** No Pati–Salam connection with healthy, propagating kinetic terms is supplied by any of the
> following routes.
> - **(NG-G1) From the metric.** Under H1–H4, every compact-type connection the rule produces is trivial on Minkowski,
>   de Sitter and universal anti-de Sitter space, flat on every spacetime locally isometric to one of them, and has
>   zero linear field strength around Minkowski space. With H5, no Pati–Salam factor is produced.
>   *THEOREM: LN Lemma 1, Theorems A–D, Corollary F (refereed 12 Oct, `REFEREE_2026-10-12.txt`).*
> - **(NG-G2) From the fibre.** Under H1 and H6, Pati–Salam acts trivially on V. Acting non-trivially on V in any other
>   way, it acts non-trivially on the graviton polarisations, and H7 excludes that charged graviton. The fibre's own
>   holonomy is the Lorentz image.
>   *THEOREM: `prop:centraliser`, `prop:holonomy`; `cor:separate` applies the cited physical theorems. The "any other
>   way" step is added here [I], and it is elementary.*
>   - The polarisations of all waves in all frames span the Lorentz-irreducible traceless subspace V₀.
>   - An algebra that acts trivially on V₀ maps into the solvable algebra of maps g ↦ ag + v (v ∈ V₀) that kill V₀.
>   - So a semisimple algebra that acts trivially on V₀ acts trivially on V.
> - **(NG-G3) From the fibre's group.** Under H8, a positive semi-definite invariant kinetic form gives no kinetic term
>   to any field that transforms non-trivially. So fields that transform non-trivially and propagate have an
>   indefinite (or negative semi-definite) kinetic form. Under H9 their negative-norm components are physical, so H0a
>   fails. In particular, a Yang–Mills term for all of so(6,4) has kinetic terms of both signs, and only k acts
>   anti-Hermitian on the spinors.
>   *THEOREM: standard Lie theory (a non-compact simple Lie algebra has no non-trivial finite-dimensional unitary
>   representation), recorded in MR §2.2 and LN §6; `prop:unitary` (i)–(ii) for the Yang–Mills and spinor cases.
>   The semi-definite phrasing is one elementary step added here [I]:*
>   - *the radical of an invariant form is a subrepresentation;*
>   - *the quotient carries a positive-definite invariant form, so it is trivial;*
>   - *by complete reducibility (Weyl), every non-trivial irreducible component lies in the radical.*
> - **(NG-G4) From K(E10).** Under H10, every odd-level generator anticommutes with γ_F, and no K(E10)-invariant
>   subspace carries one fibre chirality. So the family 16 alone is never a K(E10) module.
>   *THEOREM: KE §4 (level parity), with the 32 and the 320 as computed instances; RS `sec:structural`.*
> - **(NG-G5†) From internal isometries.** Under H11†, the coupling identity (M_D ℓ_K)² V_P f = 2/g² puts the gauge
>   orbits, or the internal volume, at the higher-dimensional Planck scale. On the null-direction space N there is in
>   addition no chiral matter, no geometric Higgs, and no stable vacuum among the flux vacua tested.
>   *PATTERN: the coupling identity is exploratory; "index zero" is analytic (Witten 1983); the rest are
>   pre-registered tests (RS `sec:gaugeorigin`, `mt:separate`, checks A17–A20).*
> - **(NG-G6†) As a composite.** Under H12†, any tie to the majorant leaves the photon massive or breaks colour, and
>   SU(4) is asymptotically free in every content considered, so matter loops cannot induce the kinetic terms below
>   the reduced Planck mass. *COMPUTED: the frozen test HLS (RS `sec:gaugeorigin`).*
>
> **(V) The vacuum.** The Standard Model vacuum orbit is not a stable minimum supplied by any of the following routes.
> - **(NG-V1) A spectral functional.** Assume H13, H15 and H16.
>   - If f ≥ 0: the rank-one spectrum is the fixed-norm maximum, and the action has no stationary point along rays, so
>     no radial vacuum below the cutoff. In the bidoublet's quadratic term about φ = 0, the down-type doublet is the
>     lighter one. *THEOREM: `prop:schur`, `prop:notree`, `prop:doublet`.*
>   - For every admissible cutoff of either sign, with H14: a preference for the rank-one spectrum at the Majorana
>     scale requires π_f < 0 at some Euclidean momentum p ≤ 2m_R, a gauge ghost, against H0a. *THEOREM: `thm:lock`
>     with `lem:formfactor`.* The extensions, proved or scanned in the fuller draft (`rem:lockscope` (i)–(iii)):
>     - for completely monotone cutoffs, Riemannian four-manifolds, compact or of bounded geometry, whose background
>       field acts trivially on the right-handed slots;
>     - for completely monotone cutoffs, flat Pati–Salam backgrounds with a parallel D_F, class by class;
>     - the Lorentzian one-sided cutoff class of Dang–Wrochna, with two pre-registered scans of 90 000 cases each and
>       no counterexample.
>   - With H14′ in place of H14, so with no assumption about who supplies the gauge kinetic terms: at a stationary
>     rank-one point of any additive functional, the six colour-triplet partner directions have mass² ∝ g′(0) =
>     −f₂Λ² < 0. For the exact flat density the shape curvature there is −4z·f₂. *LEMMA, UNREFEREED: ASA §4.2; its
>     checks are two scratchpad scripts outside the repo.* A further unrefereed inference, that even with g′(0) > 0
>     rank one is never the global minimum, is OPT §1.3's own check [I in the record]. *31 Oct: at a stationary D5 the partner lock (`../untested_corners_2026-10-31/NOTE.md` §0 item 1, refereed THEOREM under its hypotheses) gives the 56 partners of the linear arena a negative Euclidean kernel below 2m_R for every admissible cutoff and either sign of f₂.*
>     *28 Oct (obstruction audit §3 item 2): refereed on 25 Oct (`../partner_slope_lemma_2026-10-25/NOTE.md`, with its
>     scripts in that folder). It holds exactly for one sector, so this part is THEOREM grade; for added sectors see
>     H16 (§2.6).*
>   - No re-weighting fixes the shape:
>     - for one family, every gauge-invariant sector weighting keeps η/α = −4, and the sign flips only when SU(2)_R
>       and the Majorana field become ghosts; with healthy gauge terms the up-type doublet is heavy (the f₀ lock; P1
>       Finding 1.1);
>     - a₄ of any Laplace-type operator is one single trace, with shape −4 (KS-G4,
>       `SR/RESULTS_2026-09-22_krein_sector.md`); *28 Oct (obstruction audit §3 item 7): the source restricts the
>       shape −4 to "this composite" (l.108–114);*
>     - no non-negative combination of the single and double traces has a strict rank-one minimum (`prop:shapes`).
>   - Under H17 the shape coefficient η cannot cross zero along the flow (a U(8)-invariant hyperplane, to all
>     orders), and the gauge loops that break U(8) move it only at O(g⁴/16π²) per e-fold. *COMPUTED and argued: P2
>     headline 2 (l.17–24), with the two-loop check at l.315–336.*
>     *28 Oct (obstruction audit §0 item 1): "to all orders" is overstated, as P4 found on 23 Sep (P4 l.358–361). The
>     invariant hyperplane a = 0 holds for the pure-scalar flow only, and the Majorana box acts at a = 0 at one loop
>     (P2 l.355–358). What holds is that η cannot cross zero towards the Li sign at one loop, given the spectral boundary
>     data (y_M² = 8g², a(Λ) > 0); gauge loops could drive the Li sign if y_M² ≲ 5.7g² and a(Λ) ≤ 0. The part is
>     COMPUTED, so corollary (i) is unaffected.*
>   - Under H18 the declared vacuum is a saddle, with six colour-triplet tachyons at −2c₂. *COMPUTED:
>     `SR/RESULTS_2026-09-27_physical_hierarchy_hessian.md`; RS `rem:local`.*
> - **(NG-V2) Topology.** Under H19, the three leptonic Majorana bilinears ν_Rν_R, ν_Re_R and e_Re_R carry one common
>   character, so the charge bit is not separated. The only torus holonomy of this kind whose invariant components of
>   the (4,1,2) are all leptonic is W_B = exp(4πiY). *THEOREM: `prop:chargebit`, `prop:orbifold-lift`.*
> - **(NG-V3) Boundaries.** Under H20, a physical outside phase either imprints its own orientation on the inside (a
>   surface term of Josephson type) or has a symmetry larger than Pati–Salam. The one Schur-concave boundary term, the
>   chiral bag, is not the limit of any physical outside phase, and bulk plus boundary still prefer the spread.
>   *COMPUTED (frozen two-region protocol, FAIL) plus a heuristic: `rem:boundaries`; RS `sec:structural`.*
> - **(NG-V4) The fibre's geometry.** Under H21 the functional is constant on the fibre and on the space of majorants.
>   It supplies no majorant, no complex structure and no Majorana line: the data whose common stabiliser is the SM
>   (SM = stab(R, J, ℓ); BS §2.1).
>   *THEOREM, elementary: transitivity makes invariant functions constant (BY14 O7, "ESTABLISHED, THEOREM"). The
>   commutant of so(1,3) on V is spanned by 1, and there is no canonical majorant (A2W F4, citing Gate 603 and
>   S0-KREIN).*
>   It does not constrain dynamics on the separate Pati–Salam bundle. Choosing the product orbit needs no
>   non-invariant datum: "any PS-invariant potential with the right invariant signs selects rank one" (A2W F4;
>   `prop:shapes`; `prop:dressing`).
> - **(NG-V5†) Energetic selection of sectors.** Under H22†, the energies computed never select W_B: Hosotani on a
>   circle, and the exact equivariant Casimirs on S³/T* and L(3,1). *COMPUTED for those spaces (TOP §0 item 3, §4);
>   PATTERN beyond them.* *15 Oct: COMPUTED with the condensate's tree level at Test S-nu's and Test S-nu-T's carriers
>   on L(3,1): NO WINDOW (NGE; §8).*
>
> **(M) Magnitudes.**
> - **(NG-M1) One trace.** Under H16 and H23, g² = π²/(2f₀), λ = 8g²ρ, y_M² = 8g² and 3y_t² + y_ν² = 4g² hold at the
>   cutoff, for every cutoff and every trace weighting, since f₀ cancels. The last relation gives M_t = 181.7, 176.9
>   and 186.2 GeV in the three completions that keep it. The radius, and with it m_R/Λ and v/Λ, are tunings of
>   f₂Λ². *COMPUTED: the relations are exact a₄ algebra (ASA-A13; `SR/notes/dynamics_diagnosis_2026-09-25/
>   DIAGNOSIS.md` §2.1); the exclusions are frozen tests (RS `app:completions`); `prop:notree` and RS Conclusion,
>   input (v).*
> - **(NG-M2†) Planck-type boundaries.** Under H24†, with quartics starting at zero the Majorana box is the only
>   positive source for λ_s, so one coupling must be ≳ 1.05 for λ_s > 0 and ≈ 0.7 for M_t. The (M_t, M_h) window lies
>   at 10^16.12–10^17.77 GeV, outside every Planck-type scale. Test M's point at M̄_Pl lies inside the
>   theory-tolerance window W_th by 0.005 decades and outside the experimental window W_exp (PBM l.323–327).
>   *PATTERN over nine tests (QGB §1).*
>
> **Corollary (the doors).**
> - (i) **Must.** A framework that keeps 𝒦 and derives a target through a route covered by a THEOREM part must drop
>   at least one hypothesis of that part. The THEOREM parts are NG-G1–NG-G4, NG-V1's Schur and lock parts (with the
>   f₀-lock, KS-G4 and `prop:shapes` algebra), NG-V2 and NG-V4.
> - (ii) **Expected, on the record's evidence.** For the LEMMA, COMPUTED and PATTERN parts, a framework that keeps the
>   hypotheses is expected to fail as the tested cases did. That is not a logical constraint. These parts are NG-V1's
>   partner-slope, running and Hessian parts, NG-V3, NG-M1, and NG-G5†, NG-G6†, NG-V5† and NG-M2†.
>   *28 Oct (obstruction audit §3 item 2): the partner-slope part is now THEOREM grade for one sector (refereed
>   25 Oct), so for that case it belongs to (i).*
> - (iii) **Necessary, not sufficient.** Dropping one hypothesis passes one part. A route succeeds only if every part
>   that covers it is passed. For example, NG-V1 is passed only with f not ≥ 0 and both H14 and H14′ dropped, or with
>   H13, H15 or H16 dropped; and dropping H6 one way runs into H7. *31 Oct: after H14′'s regrade (CLOSED (theorem), the partner lock) the first disjunct no longer passes, unless the Majorana kinetic term or another H-dependent term is declared, which is H13.* *3 Nov: dropping H6 that way also runs into 𝒦, by Lemma G, and into H0b and H2, by Lemma F (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).*
> - (iv) **Door 0.** A framework that uses none of these routes passes through door 0. The standing premises H0a and
>   H0b, and H5 for the observed factors, are closed by observation and consistency (§3.3).

*Proof.* Each part is the result cited, under the hypotheses listed. The corollary's (i) is the contrapositive of the
THEOREM parts; (ii) restates the evidence of the others without upgrading it. ∎

### 1.5 What the record already says (novelty check)

Searched before writing, and again after the referee: the notes, the restatement and `gauge_metric_paper/`, for "no-go",
"door", "blueprint", "hypothes" and the route names.
- **A2W F4 (22 Sep)** already has the method for the vacuum wall. Its "no natural alignment" no-go lists hypotheses
  A2W-H1–H5 (a Laplace-type trace; geometric parts acting as 1 or through the Lorentz lift; f ≥ 0; static homogeneous
  comparison; the positive Hilbert trace), and "what a supplier must violate (exhaustive by construction)",
  A2W-V1–V5. NG-V1 and NG-V4 are its successors: the lock and the lemma replace its positivity premise, and the
  homogeneity statement is restricted as A2W F4 itself restricts it.
- **RS `sec:structural`** sorts the failed routes into four classes and calls itself "a diagnosis of the routes tested,
  not a no-go theorem". It names as theorems the premises of the first class, the third class in its setting, and the
  Kac–Moody obstruction. This note refines that split; it does not keep it unchanged:
  - NG-G1 (LN, 12 Oct) postdates RS's wording; RS does not state the naturality theorem;
  - NG-G3 is the finite-multiplet form of Trap 1, recorded as a theorem in MR §2.2 (8 Oct), where RS calls the class
    a pattern;
  - NG-V4 is BY14 O7's theorem, restricted as above;
  - NG-M1 and NG-V1's running and Hessian parts stay COMPUTED, as in RS.
- **BS §2–§3** has the three traps, the job list J1–J5 and the six-question screen. BS §6 asked for the theorem that
  NG-G3 cites. **BS §4.2(a)** anticipates the pattern of §4: "the ingredients that have worked (tree-level heavy
  exchange, Planck-scale boundary conditions, algebraic selection rules, holonomies)". BS §2.1 has the homogeneity
  paragraph, and DIAGNOSIS §4 the division of labour.
- **ASA §2** lists the spectral action's thirteen shared assumptions, ASA-A1–A13, each relaxed and then closed or left
  open. H13–H18 and H23 regroup them:
  - ASA-A1 → H15; ASA-A2 and ASA-A9 → H13; ASA-A3 is covered by the exact density;
  - ASA-A4 → H15 and H0b; ASA-A5 → H17; ASA-A6 → H16; ASA-A7 → H15; ASA-A8 → H18; ASA-A10 → H15;
  - ASA-A11 → §2.6 (the H13 door); ASA-A12 → H14 and H14′; ASA-A13 → H23.
- **MR §1.1** has the trilemma: a dynamical mechanism, predictions that test the bundle, and the separated reading
  cannot all hold. **MR §6** lists three ways to make V₋'s sign physical (a constraint, a choice, a tower).
- **CGB §1** tabulates 28 gauge-bundle routes, and **GBM** some 30 more.

New in this note: the A2W method extended to the gauge fields and the magnitudes, with the global-form filter of
`SPEC.md` alongside; one door table with a status per door (§3); and the pattern of §4 stated as one observation. The [I] steps are: the "any other way"
step in NG-G2; the semi-definite step in NG-G3; the light-cone analysis in §2.1 (from the referee, checked here); and
the door statuses.

## 2. The closing results and their doors

For each result: what it says, its hypotheses, where it is proved, and for each hypothesis what kind of theory drops it
and whether the record has tested that door. A hypothesis shared by several results is treated where it first matters.

### 2.1 NG-G1: the Lorentzian naturality theorem

- **Statement.** Compact-type metric-natural connections are trivial on Minkowski, de Sitter and universal anti-de
  Sitter space, and flat on spacetimes locally isometric to them. Under H4(a) they are also trivial on simply
  connected FRW spacetimes, and their linear field strength around Minkowski vanishes. So under H5 no Pati–Salam
  factor comes from the metric.
- **Hypotheses.** H1, H2, H3, H4, H5 (H5 is LN's physical premise).
- **Where.** LN §2–§3 (Lemma 1, Theorems A–D, Corollary F), with checks K1–K5 in `lorentzian_naturality_checks.py`
  (run 2, 13/13). Refereed on 12 Oct (`REFEREE_2026-10-12.txt`). It replaces Gate 538 through START_HERE's trust
  rules.
- **Doors.**
  - **H1 dropped: a Euclidean or signature-changing theory.**
    - LN Prop. E: in Euclidean signature the self-dual part of Levi-Civita is a metric-natural compact connection, the
      BPST instanton on S⁴. The obstruction is Lorentzian [R].
    - But a Euclidean base has frame type so(9) or so(10), so Pati–Salam is lost (`prop:compact`) [R].
    - [I] The Euclidean evasion gives su(2)₊ only, not Pati–Salam.
    - Signature transition: the geometric (6,4) slice is never the limit of a convergent family, and the tetrad
      contour converges in Feynman gauge only (ST §0) [R].
    - Euclidean-first quantum gravity: Test G is CONDITIONAL and fixes only a Λ weight
      (`SR/RESULTS_2026-09-24_qg_structure_tests.md`; ASA-T40) [R].
    - **Status: CLOSED** (dropping H1 loses 𝒦). The BPST evasion is recorded as a positive in §4.
  - **H2 dropped: a non-compact gauge algebra.** Gauged SO(6,4) has ghosts (`prop:unitary`). The
    Chamseddine–Mukhanov SO(7,7) tangent group gives GHOSTS / HEALTHY-BY-REDUCTION
    (`SR/RESULTS_2026-09-27_cm_enlarged_tangent_group.md`). Geometric Unity's Spin(7,7) gives ghosts the same way
    (BY14) [R]. The spin connection is natural and non-compact, but it is gravity's (LN §4). **Status: CLOSED** (this
    door leads into NG-G3).
  - **H3 dropped, first way: extra structure.**
    - *A Killing field:* Kaluza–Klein on N = (S⁵ × S³)/ℤ₂ passes kinematically and fails dynamically. None of 23
      repairs works, and the W_B lens quotient N3 repairs it only in part (RS `sec:gaugeorigin`, `rem:elementary`;
      `SR/notes/kk_repair_2026-09-27/SYNTHESIS.md`) [R]. This leads into NG-G5†.
    - *An observer, aether or foliation field:* see H0b.
    - *Observers built from curvature:* the Ricci eigenvector supplies a time direction only in non-vacuum regions,
      and FRW is isotropic and conformally flat, so it supplies no spatial axis (`MI/working/A4_critic.md` V6) [R].
    - *Matter fields:*
      - the composite connection is DEAD (HLS; NG-G6†);
      - Sakharov or NJL induction, the vector manifestation, and magnetic or holographic duals are DEAD inside the
        construction and MARGINAL as extensions (HLSL §2);
      - tautological, Berry and Wilczek–Zee connections are pull-backs (Narasimhan–Ramanan), so CLOSED-BY-RECORD
        (GBM A3) [R].
    - **Status: CLOSED (tested).**
  - **H3 dropped, second way: an independent connection, or one taken from another theory.**
    - The separated reading: the bundle is input, with an elementary connection (`cor:separate`, `rem:elementary`)
      [R]. Every surviving option of the record uses this door (OPT §3.3; GBM §0).
    - Boundary data and holography make Pati–Salam a fundamental gauge group of another theory. The record grades
      this OPEN-GENERIC (CGB §3 F). GBM B5 rates holography CLOSED-BY-RECORD: it adds only a dictionary entry. HLSL (c)
      rates it "MARGINAL as physics, DEAD as a route that derives anything from the construction" [R]. *13 Nov: literature read (`../upstream_frameworks_check_2026-11-13/NOTE.md` §3, Check H; refereed once): OPEN-GENERIC stands; where an alignment is computed (holographic composite Higgs) its inputs are declared.*
    - **Status: OPEN-GENERIC.**
  - **H3 dropped, third way: a non-local rule.**
    - H3's open-embedding clause already forces locality. So a non-local rule drops that clause and keeps only
      equivariance under global isometries or diffeomorphisms. LN Theorem A then still makes the connection trivial on
      Minkowski, de Sitter and universal anti-de Sitter space themselves, but not its "locally isometric" extension,
      which uses embeddings of small balls (LN §3) [R + I].
    - At linear order around Minkowski [I, from the referee's finding 2; the algebra was checked here]:
      - LN Theorem D's covariant analysis goes through, in class B, for coefficients that are functions of k², and for
        causal (retarded) kernels;
      - its general (R) case reduces to class B through Whitehead's first lemma on a finite-dimensional module, which
        a rule of infinite order does not provide;
      - it fails for acausal light-cone kernels. A = E ∗ (∂ᵇh_ab − ½∂_a h), with E the Pauli–Jordan function, is
        translation- and Lorentz-equivariant, and invariant under linearised diffeomorphisms (the de Donder vector
        shifts by □ξ, which E annihilates). Its linear field strength is nonzero.
      - That field strength vanishes on Ricci-flat perturbations, so it responds only to null-momentum Ricci content
        (sources), not to vacuum gravitational waves. It has no initial data of its own, so whether it counts as a
        propagating gauge boson under H5 needs an argument [I].
    - Whether a non-linear natural rule has such a linearisation is open.
    - Partial coverage elsewhere: the spectral action is non-local and the lock closes it; causal fermion systems are
      CLOSED (tested) (`../door0_cfs_2026-10-16/NOTE.md`, 16 Oct); IKKT branes are OPEN-GENERIC (`SR/notes/ikkt_2026-10/NOTE.md`) [R].
    - **Status: UNTESTED.** *24 Oct: CLOSED (data), given 𝒦 (`../door_h3_nonlocal_2026-10/NOTE.md`, 20 Oct,
      refereed). Both questions above are answered. A non-linear rule with this linearisation exists on a restricted
      domain: the displacement between the past and future harmonic coordinates of a spacetime flat outside a compact
      set; it is not universal and needs a fundamental length. And the field does not count: for every rule
      differentiable at flat space, local or not, the linear field strength reaches at most two fixed Lie-algebra
      directions and vanishes for static sources, so the sub-door reduces to H5.*
  - **H4 dropped: non-regular rules.** The record has no test. [I] Dropping clause (a) leaves Theorem A in force, so the
    connection is still trivial on Minkowski space. Without differentiability at the flat metric there is no linear
    field strength at all, so H5 still fails. Dropping clause (b) is a different matter: a group with infinitely many
    components acting discontinuously. **Status: UNTESTED.** *3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice): CLOSED (data), given 𝒦. Rules differentiable at η have F⁽¹⁾ = 0 (door H3 note, Prop. 1(c)); clause (b) is redundant for every structure group with a positive Yang–Mills term invariant under the whole group (Lemma W); the rules outside Prop. 1 have no quanta of their own (C2), a closure by definition.*
  - **H5 dropped: a factor without propagating gauge bosons.** [I] For SU(3)_c and SU(2)_L this contradicts
    observation, and left–right parity (𝒦3) then asks the same of SU(2)_R in the symmetric phase. For the leptoquark
    and B−L directions it is the premise of a Pati–Salam phase. Metric-built composites A = Σ Xᵢ dIᵢ exist, but their
    field strength is quadratic in curvature, with no vector waves (LN §4) [R]. **Status: CLOSED (data)**, given 𝒦.

### 2.2 NG-G2: the zero centraliser and the separate bundle

- **Statement.** For Lorentzian g and 1 + 4λ ≠ 0, the centraliser of ρ_V(so(1,3)) in so(V, G_λ) is zero, and in gl(V)
  it is abelian. The fibre's holonomy algebra is the Lorentz image. A Pati–Salam action on the fibre would colour the
  graviton (with the [I] step of §1.4 for actions that do not commute with Lorentz).
- **Hypotheses.** H1, H6, and H7 for the physical step.
- **Where.** `prop:centraliser`, `prop:holonomy`, `cor:separate` (check A1); `mt:separate`. Austermann's no-go record
  also states the zero centraliser (RS introduction).
- **Doors.**
  - **H6 dropped, first way: the separated reading.** See H3, second way. **OPEN-GENERIC.**
  - **H6 dropped, second way: Pati–Salam on V without commuting with Lorentz.** This gives a charged graviton.
    - The identified reading is EXCLUDED (CGB row 1) [R].
    - An orienting frame field would have c₁ ≈ 2 × 10⁻⁹ to 6 × 10⁻⁶, against |c₁ + c₃| ≲ 10⁻¹⁵
      (`rem:observers`) [R].
    - Graviweak gravi-GUTs predict charged spin two (CGB row 14) [R].
    - **Status: CLOSED, given H7.** This door therefore leads to H7. *3 Nov: also given 𝒦 alone, by Lemma G, which extends the door H9 note's gauge-plane argument (`../door_h9_redundancy_2026-10-15/NOTE.md` l.174–177, which this row never cited) and design-report Fact 2(a) to the whole group, to TDiff and WTDiff, and to vector frames and scalar time functions; and given H0b and H2 for any dynamics, by Lemma F (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`). CGB row 1's "EXCLUDED" rests on H7 and the untuned frame bound; Lemma G does not.*
  - **H7 dropped: evade the spin-two no-go theorems.**
    - The record has not examined massive, higher-derivative or non-local multiplets of spin two [I]. The
      signature-transition referee notes that an auxiliary massive spin-two formulation is not covered [R].
    - In the soldering, a kinetic term for σ describes charged spin-two fields and fails (SOL §4) [R]. *29 Oct: its
      Fierz–Pauli branch is tested and CLOSED (Test FPS; the 29 Oct note below).*
    - [I] Supersymmetry does not help: in every supergravity the graviton is an R-singlet.
    - **Status: UNTESTED**, of low value [I]: the observed graviton is massless and neutral.
    - *28 Oct (obstruction audit §4 item 3): that reason does not bear on massive or higher-derivative PS-charged
      spin-2 multiplets. The refereed grades are FD §8.4's (`../framework_design_2026-10-26/NOTE.md` l.288–302):
      massive charged towers MODEL-BUILDING; σ's charged spin two is this door, UNTESTED (29 Oct: CLOSED by Test FPS,
      below); higher-derivative and non-local UNTESTED. Supersymmetry leaves the graviton an R-singlet (above), and
      strict K2 leaves only N = 8 (`../door_h8_unitary_reps_2026-10/NOTE.md` l.464–467).*
    - *29 Oct (Test FPS, `../h7_sigma_fp_2026-10-29/NOTE.md`; frozen, run, refereed): σ's charged spin two is
      **CLOSED (tested; Part V exact)**.*
      - *For constant classical vevs and the positive internal metric δ_AB, the Fierz–Pauli branch has no
        Lorentz-invariant soldered vacuum. An invertible σ₀ leaves no internal generator unbroken and breaks the boosts;
        the Lorentz-invariant vacua have rank ≤ 1. Condensate vacua are not covered.*
      - *Its content, a PS-charged massive spin-two 10-plet with PS broken by declared fields, has no window at tree
        level in the class tested: √s ≤ 5.2 m with the best dipole. It joins the towers row (MODEL-BUILDING).*
      - *H7 stays UNTESTED, through its higher-derivative and non-local rows. The door counts are unchanged.*
    - *3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice): H7 splits. H7a, the record's uses, is CLOSED (theorem), given 𝒦. In a theory whose gauge symmetries are those the record considers with 𝒦 (Diff, TDiff, WTDiff), a compact group acting on h acts trivially, with a vector frame or a scalar time function too (Lemma G); given H0b and H2 the same holds for any dynamics (Lemma F). Graviweak and Fact 2(b) close on H7-free legs; the conformal identification's Coleman–Mandula branch is H8's, on an [I]. H7b, PS-charged spin-two content, is MODEL-BUILDING. Its higher-derivative row is a ghost with Feynman's prescription (H0a), and its fakeon branch is untested for PS-charged spin two and bounded at MODEL-BUILDING. Its non-local row has the creative round's Konstein–Vasiliev candidate, MODEL-BUILDING / CLOSED as a source of numbers (`../creative_round_so10_2026-10-29/NOTE.md` §3.10). The door counts change (§3.1, the 3 Nov update).*

### 2.3 NG-G3: finitely many fields of a non-compact group (Trap 1 as a theorem)

- **Statement.** See §1.4. Yang–Mills for so(6,4) has the Killing form, negative definite on k (21 dimensions) and
  positive on the 24 coset directions. On the spinors only k acts anti-Hermitian.
- **Hypotheses.** H8 and H9, with H0a for the conclusion.
- **Where.** `prop:unitary` (i)–(ii); MR §2.2 ("Trap 1 is a statement about finitely many fields"); LN Lemma 1, the
  same Lie-theoretic fact. BS §2.1 gives the physical reading: V₋ is the three shifts and the conformal mode, none of
  which propagates in GR, and both graviton polarisations lie in V₊.
- **Doors.**
  - **H8 dropped, first way: infinitely many fields.**
    - The Kobayashi–Ørsted minimal representation is unitary for SO(6,4) itself, with no majorant. Its bottom rung is
      (1,2,2) [R].
    - It is CLOSED as dynamics (MR §2–§5, re-checked 10 Oct in §7) [R]:
      - a mass rule needs a choice of K;
      - the light Higgs needs a tuning that loops undo;
      - Goldstone protection costs colour or brings the ghosts back.
    - The mass-rule step (exact SO(6,4) makes multiplets degenerate, so masses need K) holds for any unitary
      representation. But it costs nothing in the separated reading, where the gauge group supplies K (MR §2.1). The
      other failures are specific to the minimal representation. So other unitary representations are untested, with
      no expectation either way [I].
    - **Status: CLOSED (tested)** for the minimal representation; others UNTESTED.
    - *16 Oct result, propagated 20 Oct: **CLOSED (theorem) for scalar matter; the fermion residue is OPEN-GENERIC**
      (`../door_h8_unitary_reps_2026-10/NOTE.md`, H8N below; refereed). For scalars the argument is
      representation-independent (H8N Proposition 1): MR §4.2 and §4.4's arguments concern g and K alone, so they
      hold for every representation, and the [I] above had read them as specific; the loop instability stays [I], as
      in MR. Fermionic towers are chiral under the centre ℤ₄ (ω² = c), so N_f light families are an index between
      towers, met for every N_f with free heavy masses (H8N Propositions 2–4).*
    - *28 Oct (obstruction audit §0 items 3 and 5(c)): the scalar closure meets §3.2 item 5's pre-set criterion, an
      unprotected tuning. That criterion is naturalness, which the record does not apply to the separated reading,
      whose Higgs mass is equally unprotected (H8N l.56–57, l.484–488). If it is dropped as a screen, the sub-door is
      OPEN-GENERIC, with a worse hierarchy. That is the author's call; the status is unchanged here.*
  - **H8 dropped, second way: reduce the symmetry to K with a majorant.**
    - As a gauge label, it carries no dynamics (the separated reading).
    - As a physical field, see H0b.
    - As a sigma-model field on SO(6,4)/K, its dynamics are declared [R]:
      - by CCWZ, su(4), su(2) and the (6,2,2) get independent kinetic coefficients, so g₄ = g_L = g_R holds only if
        the minimal Tr(FMFM) is chosen (MR §1.3);
      - the coset is the scalar-manifold factor of four-dimensional N = 4 supergravity with four vector multiplets
        (GBM §1). A separate claim there, that gaugings have dimension at most 10, is recalled from memory and
        unverified.
    - The soldering is healthy only through Φ = σG⁻¹σᵀ (SOL §4–§6) [R]:
      - it forces PS × D in every vacuum found (44 of 44 general potentials, 256 of 256 single-trace), and with the
        −log|det Φ| barrier, which vacuum existence usually needs, in 100 % of single-trace and 89 % of general
        potentials;
      - it gives no numbers, Check L closed it, and it gives up the separated reading.
    - **Status: CLOSED** as a source of numbers. The soldering is the one healthy, bundle-specific dynamics the record
      has found, and it selects only the breaking pattern (§4).
      *28 Oct (obstruction audit §0 item 3): "closed as a source of numbers" is BP's MODEL-BUILDING (§3.1), so this
      sub-door is MODEL-BUILDING. The coset's couplings are declared by CCWZ, and Check L is a supply-and-tuning rule.
      The soldering also gives up the separated reading that SPEC K1 requires; SPEC K2 keeps the soldered SO(10) for
      Hyper-K anyway.*
  - **H9 dropped: GR's own way, a gauge symmetry or constraint that removes the negative components.**
    - For fermions this exists and is used: the Krein-negative half of reading A is not independent,
      Ψ = (1 + J)Ψ_p (KG §K2(b)) [R].
    - For the Higgs (Σ) sector, KG §K2(b) argues that a constraint cannot remove the negative sector without removing
      the Higgs mechanism [R]:
      - the Goldstone part is gauge, but in unitary gauge its norm becomes a tachyonic vector mass;
      - Σ as a multiplier leaves the nine vectors massless;
      - its seven physical modes generate no redundancy.
    - For the gauge vectors the record does have a removal: a compensator with a MacDowell–Mansouri-type action makes
      the coset vectors non-propagating. It goes through a majorant, and P3 C1 calls it "DEAD as a supplier
      (consistent but empty)": in unitary gauge it is exactly "PS Yang-Mills + (optionally) a massive (6,2,2)
      vector" [R].
    - Borrowing GR's constraint would need Pati–Salam to act on the metric's own fibre, the identified reading.
    - MR §6: then nothing in V₋ propagates, but the W bosons and the Higgs do.
    - **Status: CLOSED (tested)**, by a recorded argument that KG rates "med-high; an argument, not a theorem".
    - *15 Oct (H9): **CLOSED (theorem)** (`../door_h9_redundancy_2026-10-15/NOTE.md`, H9N below; refereed). The norm sign of a finite
      so(6,4) multiplet is σθ, and θ = diag(1₆, −1₄) is a central gauge element because q = 4 is even. So it commutes
      with every covariant BRST charge, and no pure-gauge state lies inside a scalar multiplet, nor inside a vector
      multiplet at fixed nonzero helicity (H9N Theorem 3). GR's own mechanism therefore cannot be copied for matter.
      KG's lock and dichotomy stand as computed; H9N §6 derives the dichotomy from the Higgs bilinears' θ-parity
      (the bidoublet is θ-odd, the (10,1,3) θ-even), so both Higgs fields are healthy only for the declared signs
      (σ₁₀, σ₁₂₆) = (−1, +1). A declared sign per multiplet plus a deletion or partner sector is the separated reading
      (P3 C1: consistent but empty) and adds no open ground.*
    - [I] Of all the doors this is the one closest to GR's own mechanism. A theorem here, or a redundancy the argument
      misses, would be a well-posed first problem for a new framework. *15 Oct: the theorem is H9N's Theorem 3.*

### 2.4 NG-G4: K(E10) level parity

- **Statement.** The level-zero lift Ω of −1 acts as (−1)^level. So every odd-level generator anticommutes with γ_F in
  every representation, and no K(E10)-invariant subspace has level-zero content of one fibre chirality.
- **Hypotheses.** H10.
- **Where.** KE §4, a proof that uses only the defining relations, with computed instances in §2–§3: the 32 is
  irreducible with image so(16,16), and the 320 is DKN's vector-spinor. RS `sec:structural`, check A26.
- **Doors.**
  - **H10 dropped, first way: another hidden symmetry.**
    - K(E9) has a chiral 16, since its level zero is so(9) and −1 ∉ SO(9); but then there is no (6,4) frame [R: KE §4,
      consistency with the literature].
    - K(DE10) has a chiral 16 (KN06 §3.3) [L, via KE].
    - [I] Neither has been built in the (6,4) frame.
    - E11 only fixes λ = −½, which is EHTW 2003 and holds for every very-extended algebra (KE Q1) [R].
    - **Status: UNTESTED** for other Kac–Moody algebras; low prior [I].
    - *9 Nov (`../h10_scoping_2026-11-09/NOTE.md`, refereed): CLOSED (theorem), for the vacuum bit η.*
      - *Odd forms fail by level parity, and frames without so(10) lose the fibre.*
      - *With a 4-form or 6-form generator, K acts on the chiral 16 through su(8,8) or sl(16,C). With 2-forms only, it
        acts through so(10,C). Each ties D5 and E.*
      - *Only K-breaking escapes, and it relocates the bit. As dynamics the door is door 0.*
  - **H10 dropped, second way: a chirality that is not the lift of −1.** The total grading γ₅ ⊗ γ_F can be kept only
    by a boost-breaking dressing. The trick is generic, and the 16̄ stays at level zero (KE S1) [R]. **CLOSED** (it
    leads to H0b).
  - **H10 dropped, third way: operators from outside K(E10).** Then the structure is no longer K(E10) (KE §4). This
    door leads back to the other routes.

### 2.5 NG-G5† and NG-G6†: isometries and composites

- **Statements and where.** See §1.4.
  - RS `sec:gaugeorigin`.
  - The KK-line results, `SR/RESULTS_2026-09-27_*`: the null-direction reduction, flux stabilisation, thresholds,
    the hybrid, the finite Higgs, and flux-vacuum stability.
  - `SR/notes/kk_repair_2026-09-27/`.
  - `SR/RESULTS_2026-09-28_hls_composite_gauge_fields.md`.
- **Doors.**
  - **H11 dropped: elementary higher-dimensional gauge fields, string gauge fields, or CSDR.**
    - The control identity concerns isometry gauge fields only (BS §4.1) [R].
    - The BS §4.1 package, the cone carrier with W_B on a small internal space, led to Test S (MARGINAL) and Test S-nu
      (OVERLAP; P_U SUPERSELECTED). The W_B sector holds D5 metastably, as a declared alternative (RS
      `rem:principles`; START_HERE, the 13 Oct block) [R].
    - CSDR on N accommodates: α₃/α₂ = 1.12 is needed at m_R, and simple indices miss by about 12 % (MR §1.6) [R].
    - String gauge fields: strict K2, together with J2 and a stable vacuum, leaves no known string class. The k ≥ 4
      heterotic class is unbuilt, and its K2 status is unknown (K2N §8; GBM §3, §5) [R].
      - *16 Oct result, propagated 20 Oct (`../heterotic_level4_count_2026-10/NOTE.md`, HLC below; refereed): the K2
        status is settled. Strict K2 forces odd levels, so level 4 is excluded by a level-matching theorem; the class
        stays open only through diagonal breaking at odd levels, a thin window on weights, and nothing has been built.*
    - **Status: MODEL-BUILDING.**
  - **H12 dropped: larger matter content or a holographic dual.**
    - Induction needs at least 13 vector-like 16 + 16̄ pairs, or 7 pairs of (10,1,3) + (10,3,1) (CGB row 17) [R].
    - A holographic dual makes Pati–Salam a fundamental five-dimensional gauge group (HLSL (c)) [R].
    - **Status: OPEN-GENERIC** at best.

### 2.6 NG-V1: the spectral functional

- **Statement.** See §1.4.
- **Hypotheses.** H13, H15 and H16 throughout; H14 for the lock part, H14′ for the partner-slope part; H17 for the
  running; H18 for the Hessian; H0a for the ghost conclusion.
- **Where.**
  - RS `sec:dynamics`: `lem:density`, `prop:notree`, `prop:schur`, `lem:formfactor`, `thm:lock`, `rem:lockscope`,
    `prop:shapes`, `prop:doublet`.
  - P1 Finding 1.1; `SR/RESULTS_2026-09-22_krein_sector.md` (KS-G4); P2 headline 2.
  - The Hessian results; ASA §4.2.
  - ASA §1 lists 45 variants (ASA-T1–T45). Every in-class route among them ends on one of these results (ASA §4.1).
- **Scope note.** The fourteen-dimensional total-space trace (Y¹⁴) is covered by the same results and by two
  obstructions of its own (BY14 O1–O8; OPT §2) [R]:
  - the (7,7) operator is ultrahyperbolic, with no absolute trace;
  - the fibre has no compact Clifford–Klein form (Morita, arXiv:1310.7096).
- **Doors.**
  - **H13 dropped: a non-additive or non-fermion-induced vacuum term.**
    - *Li's regime*, a negative single trace under a dominant positive double trace, has a strict rank-one minimum
      (`prop:shapes`). But the spectral action supplies no double trace (Karimi, cited in RS). Declared as Q9 it
      works, predicts nothing, breaks within 0.3 e-folds of Λ, and leaves the leptoquark degenerate (ASA-T23) [R].
    - *Other double traces have the wrong sign or none.* Integrating out σ gives a negative double trace (ASA-T12).
      The Einstein-frame double trace is shape-blind (BS §4.4) [R].
    - *A hard constraint:* D5 as the CCM axiom (`rem:orderone`, `ass:vacuum`). A soft penalty cannot impose it,
      since it grows only as the fourth power of the tachyon amplitude [R]. This is input.
    - *Heavy bosonic exchange:* the (1,1,3) of Test J aligns the condensate, as an extension (ASA-T39) [R].
      *28 Oct (obstruction audit §3 item 6): Test J's heavy field is the precursor X ≅ (4,1,2), which strict K2
      excludes. On the strict-K2 linear arena the (1,1,3) alone is colour-blind
      (`../vacuum_bit_loop_2026-10/iterations/ITER_04.md` l.318–327).*
    - *A supertrace with bosonic partners:* its D-term prefers the spread, η/α = −3.2 (ASA-T20). A two-sector
      supertrace leaves a tuned Li window, 1/33 < t < 1/24 (ASA-T21) [R].
    - *Entropy and maximum-entropy principles:* DEAD (ASA-T27) [R].
    - *Non-additive actions:* the causal action of causal fermion systems is not a single trace. It is CLOSED
      (tested) (`../door0_cfs_2026-10-16/NOTE.md`, 16 Oct). CFS's chirality comes from a regularisation asymmetry that leaves a
      sterile ν_R, and without it CFS's own rule gives a mirror-symmetric Pati–Salam. The causal action drops H13,
      but the vacuum is input and the choice of group is declared (CL p. 356) [R].
    - *Real-time selection:* the shape masses, of order m_R², exceed H², so inflation cannot freeze them (ASA-A11)
      [R: an ASA inference, unrefereed].
    - **Status: MODEL-BUILDING.** RS open problem (b) asks for "a bosonic principle that is not induced by fermions,
      the only kind that Theorem thm:lock leaves open for a dynamical vacuum". No principle of that kind has been
      found; every instance in the record is declared.
  - **H14 dropped: elementary gauge fields with declared kinetic terms (reading (vii), `rem:elementary`).**
    - The partner-slope lemma uses no kinetic term, so this alone reopens nothing (ASA §4.2) [R].
    - A fundamental Yang–Mills term with a Krein-signed finite functional leaves Σ a ghost and the Pati–Salam → SM
      vectors tachyonic (KG §K2(c)) [R].
    - **Status: CLOSED (tested)**, through the unrefereed lemma. *28 Oct: CLOSED (theorem). The lemma was refereed on
      25 Oct and holds exactly for one sector (`../partner_slope_lemma_2026-10-25/NOTE.md`); by the H9 precedent the
      door is CLOSED (theorem) (obstruction audit §0 item 3).*
  - **H14′ dropped, jointly with H14.** While H14 holds, the lock closes NG-V1 whatever the sign of f₂ (`thm:lock`).
    - *First way: f₂ < 0.* The trace's Einstein–Hilbert term is then repulsive, and gravity must come from elsewhere.
      The same sign makes the origin non-tachyonic. With a sign-changing f, the trace can still fix the radius at a
      first-order-type minimum, and f then carries m_R, as in input (v) (ASA §4.2(b)) [R].
    - *Second way: the radius fixed outside the trace.* Then f must be negative on [0, (m_R/Λ)²]: the cutoff function
      carries m_R, which is the "relabelling" (ASA §4.2(b)). With H14 kept, f₀ < 0 would be a ghost (g² < 0) [R + I].
    - **Status: MODEL-BUILDING**, and only with H14 dropped too. *31 Oct: CLOSED (theorem), by the partner lock (`../untested_corners_2026-10-31/NOTE.md` §0 item 1 and §3; `../untested_corners_2026-10-31/PSC/REPORT.txt` §3.5.2; refereed), whenever the trace that induces the Majorana kinetic term carries all the H-dependence apart from functions of tr HH†: in both ways the 56 partners at D5 (on the linear arena) have a negative Euclidean kernel below 2m_R, for every admissible cutoff. A declared extra H-dependent term, or a declared Majorana kinetic term, is H13 (MODEL-BUILDING).*
  - **H15 dropped: leave the lock's setting.**
    - Curved backgrounds: CLOSED for completely monotone cutoffs. Forty-two non-monotone cutoffs prefer rank one
      only on backgrounds at the cutoff scale (`rem:lockscope` (i); Test B) [R].
    - Flat connections: for completely monotone cutoffs the lock holds class by class. Across classes rank one wins
      only near the cutoff, and then no Higgs zero mode survives (`rem:lockscope` (ii); `prop:chargebit`) [R].
    - Lorentzian signature: CLOSED in the one-sided class. Beyond it only non-covariant regulators remain, so the door
      leads to H0b (RS open problem (a); ASA-A4) [R: ASA's "[R + I]"].
    - Non-flat broken-direction backgrounds beyond quadratic order: RS open problem (a). ASA-A7 judges it physically
      empty for a homogeneous Lorentz-invariant vacuum, since instantons are suppressed by about 10⁻¹²³ [R: an ASA
      inference, unrefereed].
    - Several families: the datum needs one common product line (`rem:families`). Both locks act family by family
      (ASA-A10) [I in the record]. The family-graded trace is DEAD (ASA-T19) [R].
    - The bidoublet switched on: see H18.
    - **Status: CLOSED (tested).** RS open problem (a) is still open; ASA assesses it as physically empty or
      Lorentz-violating [I in the record].
  - **H16 dropped: a different finite datum.**
    - Any added fermion trace is closed by the lemma (ASA-A6) [R].
    - Stephan-type almost-commutative extensions would change the sum rule, as model building (ASA-A13) [R].
    - Grand symmetry and twisted triples: the direction is input, and any Laplace-type twisted trace is a single trace
      (ASA-L6, ASA-T9–T10) [R]. *31 Oct (Test TWR, `../untested_corners_2026-10-31/NOTE.md` §4, refereed): for the grading twist with 2103.15643's relaxed fluctuations, A1 = A3 is Laplace type (KS G4) and prefers the composite cone's spread, the ρ-adjoint action is not defined, and the fermionic-form action is a convex 3D density: CLOSED (tested).*
    - The eight (J, β) data leave the equalizers and fluctuations unchanged (ASA-A6) [R].
    - **Status: MODEL-BUILDING.** Fermionic changes are closed; bosonic additions are model building.
      *28 Oct (obstruction audit §3 item 2; PSL, refereed 25 Oct): "any added fermion trace is closed" is false on the
      cone.*
      - *Fermionic changes are closed on the linear arena: at least 42 tachyons when f₂ > 0, for added sectors
        y_B(H − cP₆H) (PSL l.47–48, l.82–88).*
      - *They are MODEL-BUILDING on the cone, where the cone is an admissible arena: declared Yukawas, a sign-changing
        cutoff, a vacuum at the cutoff scale (PSL l.119–126).*
      - *Whether the cone is admissible under strict K2 is open (obstruction audit §0 item 5(a)).*
  - **H17 dropped: non-perturbative quantisation (random NCG, Dirac ensembles).** Untested. Eigenvalue repulsion
    favours the spread, so the expected sign is wrong (ASA-A5, marked [S] there; GBM A5d) [R]. **Status: UNTESTED.** *31 Oct (Test DE, `../untested_corners_2026-10-31/NOTE.md` §1, refereed; as registered INCONCLUSIVE, one check mis-designed; with the declared deviation D1, CLOSED (theorem + tested); graded tested here): CLOSED (tested) for the finite-ensemble (random NCG) and averaged-geometry readings: no weight or coupling tested puts weight near rank one, and averaging over extra geometries with a convex cutoff keeps the spread. Repulsion makes typical spectra less equal, so the [S] is wrong as worded; it also suppresses the rank-one stratum (21 of the 28 powers of ε), so its conclusion holds. The 4D path integral at the spectral action's perturbative couplings is the perturbative H17 (loops), as DE's protocol registered (its §4) [I].*
  - **H18 dropped: v comparable to w.** This is the regime where CCvS report a local minimum. The record finds that
    point marginal, with massless leptons and a tachyonic Σ direction (`rem:local`) [R]. **Status: CLOSED (data).**

### 2.7 NG-V2–NG-V5: topology, boundaries, the fibre's geometry

- **Statements and where.** See §1.4.
  - `prop:chargebit`, `prop:orbifold-lift`;
  - `rem:boundaries`, `SR/RESULTS_2026-09-23_two_region_boundary.md`;
  - TOP §0–§4;
  - BS §2.1, BY14 O7, A2W F4.
- **Doors.**
  - **H19 dropped: global data outside the canonical classes.**
    - The orbifold S¹/(ℤ₂ × ℤ₂′) does everything at the zero-mode level, but only with the free intrinsic parities of
      field theory, which are inputs. The spectral-triple implementation fixes them, and then no Higgs zero mode
      survives (TOP §0 item 2; `prop:orbifold-lift`) [R].
    - Holonomies that break SU(3) × SU(2)_L, or lose the Higgs zero mode, do not give the Standard Model.
    - Non-flat topology (instantons) is suppressed (ASA-A7) [R: an ASA inference].
    - **Status: MODEL-BUILDING.** The theorem closes only the canonical classes. The colour half of D5 enters
      through W_B as a declared sector (§4).
  - **H20 dropped: unphysical boundary conditions.** The chiral bag is Schur-concave and makes the up-type doublet
    lighter, but it is area-suppressed and not the limit of any physical phase (`rem:boundaries`) [R].
    **Status: CLOSED (tested).**
  - **H21 dropped: let the vacuum functional depend on data the fibre's geometry does not supply.**
    - The ways the record knows:
      - an observer or majorant as a field (→ H0b);
      - a Pati–Salam-invariant potential on the separate bundle with the Li sign (→ H13; declared);
      - a sector (→ H19, H22†).
    - No non-invariant datum is needed to select the orbit (A2W F4) [R]. What is missing is a reason for the
      orbit-selecting sign or sector.
    - The principles of `rem:principles` were each found equivalent to the datum, circular, insufficient, selecting
      against it, declared, or available only in the identified reading [R].
    - **Status: MODEL-BUILDING:** every route through this door that works is declared.
  - **H22† dropped: a sector weight that is not an energy.**
    - Candidates: a non-Casimir weight in a sum over topologies, an initial-condition measure, or a superselection
      rule.
    - Test S-nu shows the W_B sector holds D5 metastably for spectra that make the baryon asymmetry at their own link
      W_R mass (1.0–2.4 × 10¹³ GeV), clearing the pre-registered margin up to 26-fold under one X-parity. That is a
      choice of sector, not a selection (RS `rem:principles`, Conclusion; START_HERE, the 13 Oct block) [R].
    - The other recorded candidates do not select:
      - the no-boundary state: Test G CONDITIONAL;
      - anomalies and cobordism: a filter, not a selector (TOP §6.4);
      - swampland arguments: CLOSED-NEW as a selector (GBM B1);
      - decoherence: cannot stabilise a saddle (BS §4.4) [R].
    - **Status: UNTESTED** as a principle. *15 Oct: MODEL-BUILDING. Seven classes screened (DN, CSP): none selects W_B
      without presupposing the Standard Model or declaring the sector, which stays a declared initial condition (§8).*

### 2.8 NG-M1 and NG-M2†: magnitudes

- **Statements and where.** See §1.4.
- **Doors.**
  - **H23 dropped: separate normalisations for the bosonic terms.** The sum rule then goes, but nothing replaces it.
    - Test M (the multiple-point principle with parity) is PASS-SHARP at M̄_Pl (M_t = 173.53 GeV). It FAILS at M_Pl by
      0.29 GeV (Test T4), and is BROKEN with the covariant (10,1,3) (Test LD) [R].
    - Test M-Σ SURVIVES, but in a window of 10^15.25–10^17.2 GeV, not at the Planck scale [R].
    - "Close" is mostly the SM's own near-criticality: about +2.6 GeV in M_t at fixed M_h (BS §2.5; DIAGNOSIS) [R].
    - **Status: MODEL-BUILDING:** no number has been derived.
  - **H24† dropped: non-zero boundary quartics or another boundary scale.** Non-zero quartics are inputs. The window
    lies outside every Planck-type scale. The radiative Coleman–Weinberg reading puts Pati–Salam breaking at about
    9.5 × 10¹⁸ GeV, 1.9 × 10⁵ times m_R (QGB §4) [R]. **Status: CLOSED (tested)** for the standard forms.

### 2.9 The standing premises

- **H0a dropped: accept ghosts or tachyons** (Lee–Wick, fakeons, Krein-negative sectors).
  - The lock needs a Euclidean π_f < 0, not a timelike pole, so fakeon prescriptions do not evade it (BS §4.4) [R].
  - The table in `MI/ADDENDUM_2026-09-23_other_side.md` §2 tried a Krein-negative R sector, a family Krein form (2,1),
    Lee–Wick, Legendre, GHP and a signature surface: all dead (ASA-T29) [R].
  - A ghost Σ couples to healthy gluons, the bidoublet and gravity, the ingredients of vacuum decay. Ghosts with a
    Lorentz-conserving cutoff are excluded (Cline–Jeon–Moore, via KG §K2(b)) [R, L].
  - **Status: CLOSED (tested).**
- **H0b dropped: Lorentz violation** (a physical observer or aether field, a foliation, or a Lorentz-violating
  ultraviolet).
  - An observer that orients the Majorana condensate has c₁ ≈ 2 × 10⁻⁹ to 6 × 10⁻⁶, against |c₁ + c₃| ≲ 10⁻¹⁵
    from GW170817 (`rem:observers`) [R].
  - The escape c₃ = −c₁ is open. But it either leaves the frame unobservable (Maxwell in a nonlinear gauge) or needs
    tunings, and a tuned frame supplies the polarisation and nothing more. An isotropic universe supplies no spatial
    axis (`rem:observers`; TD §3) [R].
  - Fermi-point emergence is DEAD (HLSL f3) [R].
  - Lorentzian spectral actions beyond the one-sided class need non-covariant regulators (ASA-A4) [R: ASA's "[R + I]"].
  - **Status: CLOSED (data).** The tuned escape is at best OPEN-GENERIC: it buys only the polarisation.

### 2.10 Door 0: a framework that uses none of the routes formalised

- The record's nearest examples:
  - IKKT: the content match is CLOSED, and the brane route OPEN-GENERIC (`SR/notes/ikkt_2026-10/NOTE.md`) [R];
  - causal fermion systems: CLOSED (tested) (`../door0_cfs_2026-10-16/NOTE.md`, 16 Oct; was UNCLEAR, GBM A1) [R];
  - the fourteen-direction theories: BLOCKED (`SR/notes/fourteen_directions_2026-10/NOTE.md` §A) [R];
  - generalised geometry: CLOSED-NEW (GBM A2) [R];
  - deconstruction and fuzzy extra dimensions: OPEN-GENERIC (CGB §3 F) [R].
- **Status: OPEN-GENERIC** (16 Oct; was UNCLEAR). Every named candidate is closed, blocked or OPEN-GENERIC;
  frameworks not yet named are untested. The record's screens (`SPEC.md` R1–R5 and the companion screens) are the entry test.

## 3. The doors: open versus closed

### 3.1 Table

Status vocabulary:
- **CLOSED (theorem)**: the door leads into another theorem, or dropping the hypothesis loses 𝒦.
- **CLOSED (data)**: dropping it contradicts observation.
- **CLOSED (tested)**: frozen or computed tests, scans, or a recorded argument.
- **MODEL-BUILDING**: works only by declaring the missing piece; the input count does not fall.
- **OPEN-GENERIC**: works, but derives nothing from the bundle (the 7 Oct genericity screen).
- **UNTESTED** / **UNCLEAR**.

| door | what drops it | the record's verdict | status |
|---|---|---|---|
| H0a health | ghosts, Lee–Wick, fakeons, Krein-negative sectors | all dead; the lock needs Euclidean π < 0 | CLOSED (tested) |
| H0b Lorentz invariance | aether, observer field, foliation, LV ultraviolet | GW170817; tuned escape buys only the polarisation | CLOSED (data) |
| H1 Lorentzian base | Euclidean, signature change | loses PS; BPST gives su(2)₊; slice never a limit | CLOSED (theorem) |
| H2 compact type | gauged SO(6,4), SO(7,7), Spin(7,7) | ghosts (leads into NG-G3) | CLOSED (theorem) |
| H3, extra structure | Killing field (KK), curvature observers, matter composites | KK fails dynamically; composites dead | CLOSED (tested) |
| H3, independent connection | the separated reading; holography | the record's answer; derives nothing | OPEN-GENERIC |
| H3, non-local rules | H3 without open-embedding functoriality | light-cone kernels evade on a restricted domain, but no rule gives a static field or more than two Lie directions (door H3 note, 20 Oct) | CLOSED (data), given 𝒦 |
| H4 regularity | non-smooth rules; wild groups | not examined. 3 Nov (doors H4/H7 scoping, refereed twice): a rule differentiable at η in the door H3 note's sense (its (P2), (P3)) has F⁽¹⁾ = 0 whatever its order or class (its Prop. 1(c)); Lemma W makes clause (b) redundant for every structure group with a positive Yang–Mills term invariant under the whole group, so Prop. 1 covers wild groups; a rule outside Prop. 1 (not differentiable at η, or non-local with a non-tempered kernel) has, like every functional of the metric, no quanta of its own (door H3 note, C2), a closure by definition. The door reduces to H5 | CLOSED (data), given 𝒦 (3 Nov; was UNTESTED) |
| H5 propagation | factors without gauge waves | ~~contradicts gluons and W~~ [Corrected 13 Nov 2026 after the S5 referee read: the corollary needs a no-composites premise (gauge bosons not composites or bound states of metric fluctuations, field strength nonzero at first order in h) and the structure-group hypothesis of LN Theorem A or H4/H7 Lemma W; see standalone_papers/S5_naturality/REFEREE_S5_2026-11-13.txt, M1.]; LR parity | CLOSED (data) |
| H6 fibre action | PS on V, not commuting with Lorentz | charged graviton, given H7. 3 Nov (doors H4/H7 scoping, refereed twice): also given 𝒦 (Lemma G) or given H0b and H2 (Lemma F) | CLOSED (theorem) |
| H7a spin-two premises, as the record uses them | PS on the metric's fibre V (or its spinor module) without BDGH, Weinberg–Witten or Coleman–Mandula; an internal algebra identified with Lorentz symmetry | 3 Nov (doors H4/H7 scoping, refereed twice): the four uses that put PS on V (NG-G2's "any other way", cor:separate, the indefinite-trace lemma's horn 1, FD §7's P1) close without H7. Lemma G: in a theory whose gauge symmetries shifting h are those of Diff, TDiff or WTDiff (or Diff × Weyl), a compact connected group acting pointwise on h must preserve every pure-gauge plane, which only a solvable algebra with real spectra does (for Diff, the scalars), so it acts trivially; a vector frame or a scalar time function does not change this (joint gauge planes). Lemma F: given H0b and H2, the same for any dynamics. Graviweak closes on its H7-free legs (complexification; no real so(1,3) → so(4)), and the design report's Fact 2(b) by Lemma G; the conformal identification is H8's, and its Coleman–Mandula branch rests on the door H8 note's [I] (the tower scale). Left: frames or foliations that break diffeomorphism invariance, H0b's branch, where H7's theorems do not apply as stated; a second metric's massive combination is H7b's | CLOSED (theorem), given 𝒦 (3 Nov; was UNTESTED, inside the H7 row) |
| H7b PS-charged spin-two content | massive, higher-derivative or non-local spin-2 multiplets | 29 Oct (Test FPS, refereed): σ's Fierz–Pauli branch CLOSED (tested; Part V exact, for constant classical vevs); massive charged towers MODEL-BUILDING (FD §8.4). 3 Nov (doors H4/H7 scoping, refereed twice): given H0b (Lemma F), or for gauge spin-two fields given 𝒦 (Lemma G), the colour of a spin-two field is a species index, as for a second metric's massive combination; higher-derivative, a ghost with Feynman's prescription (H0a), its fakeon branch untested and bounded at MODEL-BUILDING; non-local, the creative round's Konstein–Vasiliev candidate, MODEL-BUILDING / CLOSED as a source of numbers (its §3.10) | MODEL-BUILDING (3 Nov; was UNTESTED, inside the H7 row) |
| H8, infinite towers, scalars | infinite towers of scalars (other unitary representations) | 16 Oct result, propagated 20 Oct: theorem (H8N Prop. 1): in every unitary representation the mass is only K-invariant, so the lowest rung's mass is free; g has no colour-singlet weak doublet, and no tower a shift symmetry; loops [I], as in MR. Was (one H8 row): minimal rep CLOSED, others untested. 28 Oct: closes on §3.2 item 5's naturalness criterion; OPEN-GENERIC if that is dropped (the author's call; obstruction audit §0 item 5(c)) | CLOSED (theorem; was CLOSED (tested) for the minimal rep, others untested) |
| H8, infinite towers, fermions | infinite towers of fermions | 16 Oct result, propagated 20 Oct: chiral under the centre ℤ₄ (ω² = c), so N_f families are an index between towers, met for every N_f with free heavy masses (H8N Props. 2–4); nothing derived | OPEN-GENERIC (16 Oct; was untested, inside the H8 row) |
| H8, majorant reduction | coset, soldering | coset and soldering give no numbers. 28 Oct: "closed as a source of numbers" is MODEL-BUILDING (§2.3; obstruction audit §0 item 3). 6 Nov (`../gauge_loop_so77_2026-11-05/REPORT.md` §§1 and 9–11, refereed): the explicit Spin(7,7) class with a soldered Lorentzian plane (Tests SO77 and SO77-N, the report's Workstreams 2–4) is healthy as an effective theory with an auxiliary gravitational connection and fits the couplings only by declared block coefficients or a fitted majorant scale; the heavy vectors of its equal-coupling version reach their tree-unitarity limit by about 3×10¹⁵ GeV (Workstream 6). Grade unchanged | MODEL-BUILDING (28 Oct; was CLOSED (tested)) |
| H9 no redundancy | a GR-type constraint on matter's V₋ | 15 Oct: theorem (H9N Thm 3): the norm sign σθ is a central gauge element (q = 4 even), so no pure-gauge state lies inside a scalar multiplet; declared sign plus deletion is the separated reading (P3 C1). Was: argument for Σ (med-high); vectors via a majorant only | CLOSED (theorem; was CLOSED (tested)) |
| H10 K(E10) | other Kac–Moody hidden symmetries | K(E9) loses (6,4). 9 Nov (`../h10_scoping_2026-11-09/NOTE.md`, refereed; with LR §2.2 and KE §4): odd forms fail by level parity; DE10 and K(E9) lose the frame; D10 is finite and η-blind; with a 4-form or 6-form generator the K-image on the chiral 16 contains su(8,8), so D5 and E are K-conjugate (the blindness lemma); K-breaking backgrounds relocate the bit. As dynamics it is door 0 | CLOSED (theorem), for the vacuum bit η (9 Nov; was UNTESTED) |
| H11† isometry gauge | elementary higher-dim, string, CSDR | W_B package declared; CSDR accommodates; 16 Oct result, propagated 20 Oct: strict K2 forces odd heterotic levels, so higher-level PS is open only via diagonal breaking, unbuilt (HLC) | MODEL-BUILDING |
| H12† composite | large-N content, holography | MARGINAL extension; PS input in 5D | OPEN-GENERIC |
| H13 one additive trace | Li double trace, constraint, heavy exchange; 6 Nov: gauge loops from a shape-neutral start | works only declared; RS open problem (b). 6 Nov (`../gauge_loop_so77_2026-11-05/REPORT.md` §§1 and 4, refereed; Test GL, the report's Workstream 1): gauge loops from a shape-neutral start set the direction on the decuplet-only carrier but give no vacuum at m_R under control, with premises B1–B3, λ_N and Λ_b declared. Grade unchanged | MODEL-BUILDING |
| H14 same-trace kinetic | elementary gauge fields | closed by the partner-slope lemma (refereed 25 Oct: exact for one sector) | CLOSED (theorem) (28 Oct; was CLOSED (tested)) |
| H14′ same-trace gravity | f₂ < 0; radius from outside (with H14 dropped) | f carries m_R. 31 Oct (untested-corners note §0 item 1, refereed THEOREM): whenever the trace that induces the Majorana kinetic term carries all the H-dependence apart from functions of tr HH†, the 56 partners at D5 (on the linear arena) have a negative Euclidean kernel below 2m_R for every admissible cutoff, whatever holds the radius; a declared extra H-dependent term, or a declared Majorana kinetic term, is H13 | CLOSED (theorem) (31 Oct; was MODEL-BUILDING) |
| H15 lock setting | curved, flat-connection, Lorentzian, non-constant, families | extensions and scans; open problem (a) open. 29 Oct (indefinite-trace lemma, refereed; §9.1): NAS Fact 1 holds for every PS-invariant weight, so at tree level on the strict-K2 linear arena (φ = 0, constant fields, no gauge background) no Y¹⁴ trace over a separate factor gives η_eff, for definitions in the lemma's §2(b) class; on the fibre's own spinor module the trace is the charged graviton, closed given H7 (3 Nov: closed without H7 too; doors H4/H7 note, Lemmas F and G). The lock extends beyond a₄ within the lemma's (S4)–(S6) (weights trivial on the 4D factor, a regulator that is a function of the total D², a finite effective cutoff, a real trace); split or product regularisations escape it. The cone is closed within the lemma's §2(d) class (B3 tachyonic, B4 a regulator choice). Not examined: the one-loop carriers with per-sector cutoffs (31 Oct: examined by Test PSC; no route-B2 pair in the registered family is healthy at D5, so they do not arise there). The (7,7) trace's definability stays open as mathematics | CLOSED (tested) |
| H16 finite datum | extra fermions, twisted triples, bosonic partners | fermions closed on the linear arena, MODEL-BUILDING on the cone if it is admissible (28 Oct, PSL); bosons model building | MODEL-BUILDING |
| H17 perturbative | random NCG, non-perturbative | expected wrong sign (repulsion). 31 Oct (Test DE, untested-corners note §1, refereed; as registered INCONCLUSIVE, CLOSED with the declared deviation D1): finite Dirac ensembles on the strict-K2 linear arena put no weight near rank one at any coupling tested (the measure vanishes there as ε²⁸, and the classical action prefers S8); averaging over extra geometries with a convex cutoff keeps the spread; the [S] was half right. The 4D path integral at the spectral action's perturbative couplings is the perturbative H17 (loops), as DE's protocol registered [I] | CLOSED (tested) (31 Oct, for the finite-ensemble and averaged-geometry readings; was UNTESTED) |
| H18 hierarchy | v ~ w | excluded by data | CLOSED (data) |
| H19 SM topology | free intrinsic orbifold parities | do the job, as inputs | MODEL-BUILDING |
| H20 physical outside | chiral bag | area-suppressed and unphysical; FAIL | CLOSED (tested) |
| H21 fibre geometry alone | observer field, Li-sign potential, sector | leads into H0b, H13, H19, H22† | MODEL-BUILDING |
| H22† energetic selection | a non-energetic sector weight | W_B holds D5 metastably; screened 14–15 Oct over seven classes, none selects it; energetics NO WINDOW (§8). 28 Oct: computed with an elementary bulk X_R, X_L, which reaches strict K2 only through DN's [I] carry-over to the constrained cone (obstruction audit §0 item 5(a)) | MODEL-BUILDING (15 Oct; was UNTESTED) |
| H23 one trace for all | separate normalisations; criticality | Test M fragile; window below Planck | MODEL-BUILDING |
| H24† Planck boundary | other boundary data | λ_s squeeze; radiative reading ×1.9 × 10⁵ | CLOSED (tested) |
| 0 none of the routes | matrix models, causal fermion systems, ... | IKKT generic; CFS CLOSED (tested) 16 Oct | OPEN-GENERIC |

Counts, by row (30 rows: the 27 hypotheses, H3 split into three sub-doors, and door 0):
- closed, 14:
  - CLOSED (theorem) 4: H1, H2, H6, H9;
  - CLOSED (data) 3: H0b, H5, H18;
  - CLOSED (tested) 7: H0a, H3 with extra structure, H8, H14, H15, H20, H24†;
- MODEL-BUILDING 8: H11†, H13, H14′, H16, H19, H21, H22†, H23;
- OPEN-GENERIC 3: H3's independent connection, H12†, door 0;
- UNTESTED 5: H3's non-local rules, H4, H7, H10, H17;
- UNCLEAR 0 (door 0 moved to OPEN-GENERIC on 16 Oct).

*These counts summarise the table; they are not a measure of anything. Updated 15 Oct: H22† moved from UNTESTED to
MODEL-BUILDING (§8); H9 moved from CLOSED (tested) to CLOSED (theorem) (H9N). Updated 16 Oct: door 0 moved from UNCLEAR to OPEN-GENERIC
(`../door0_cfs_2026-10-16/NOTE.md`).*
*Updated 20 Oct (16 Oct result; H8N §7): the H8 row is split into three sub-doors, so the table has 32 rows and the
list above becomes: closed 15 (theorem 5, adding H8 for scalars; data 3; tested 7, with H8's majorant reduction in
place of H8); MODEL-BUILDING 8; OPEN-GENERIC 4, adding H8 for fermions; UNTESTED 5.*
*Updated 24 Oct (door H3 note, 20 Oct; its §7): H3's non-local rules move from UNTESTED to CLOSED (data), given 𝒦.
The counts become: closed 16 (theorem 5; data 4, adding H3's non-local rules; tested 7); MODEL-BUILDING 8;
OPEN-GENERIC 4; UNTESTED 4 (H4, H7, H10, H17).*
*Updated 28 Oct (obstruction audit, `../obstruction_audit_2026-10-28/NOTE.md` §0 item 3, refereed): H8's majorant
reduction moves from CLOSED (tested) to MODEL-BUILDING, and H14 from CLOSED (tested) to CLOSED (theorem). The counts
become: closed 15 (theorem 6, adding H14; data 4; tested 5); MODEL-BUILDING 9; OPEN-GENERIC 4; UNTESTED 4. If the author
drops §3.2 item 5's naturalness criterion, H8's scalar sub-door becomes OPEN-GENERIC: closed 14 (theorem 5),
OPEN-GENERIC 5.* *Updated 31 Oct (`../untested_corners_2026-10-31/NOTE.md` §6, refereed): H14′ moves from MODEL-BUILDING to CLOSED (theorem), by the partner lock, and H17 from UNTESTED to CLOSED (tested), for its finite-ensemble and averaged-geometry readings (Test DE; as registered INCONCLUSIVE, CLOSED with the declared deviation D1). The counts become: closed 17 (theorem 7, adding H14′; data 4; tested 6, adding H17); MODEL-BUILDING 8; OPEN-GENERIC 4; UNTESTED 3 (H4, H7, H10). If §3.2 item 5's criterion is dropped: closed 16 (theorem 6) and OPEN-GENERIC 5.* *Updated 3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice): H7's row is split into H7a, the record's uses of H7, and H7b, PS-charged spin-two content, so the table has 33 rows. H4 moves from UNTESTED to CLOSED (data), given 𝒦; H7a is CLOSED (theorem), given 𝒦; H7b is MODEL-BUILDING. The counts become: closed 19 (theorem 8, adding H7a; data 5, adding H4; tested 6); MODEL-BUILDING 9, adding H7b; OPEN-GENERIC 4; UNTESTED 1 (H10, low prior). If §3.2 item 5's criterion is dropped: closed 18 (theorem 7) and OPEN-GENERIC 5.* *Updated 6 Nov (`../gauge_loop_so77_2026-11-05/REPORT.md`, refereed): H8's majorant-reduction row gains the explicit Spin(7,7) class, and H13 gains gauge loops from a shape-neutral start as a way to drop it. Both stay MODEL-BUILDING, and the counts do not change.* *Updated 9 Nov (`../h10_scoping_2026-11-09/NOTE.md`, refereed: no MUST-FIX, its lemma confirmed with independent code; applied at the author's request): H10 moves from UNTESTED to CLOSED (theorem), for the vacuum bit η. The counts become: closed 20 (theorem 9, adding H10; data 5; tested 6); MODEL-BUILDING 9; OPEN-GENERIC 4; UNTESTED 0. If §3.2 item 5's criterion is dropped: closed 19 (theorem 8) and OPEN-GENERIC 5.*

### 3.2 The doors left open

Untested or unclear, with what would decide each [I]:
1. **Non-local rules (H3).** Two questions: does any non-linear natural rule have the light-cone linearisation of
   §2.1; and does a composite with no initial data of its own count as a propagating gauge boson under H5? Hours of
   algebra each.
   *24 Oct (door H3 note, 20 Oct): answered, yes on a restricted domain and no. The sub-door is CLOSED (data), given
   𝒦 (§3.1), so H3 leaves this list.*
2. **Non-regular rules (H4).** Clause (a) alone looks empty, since without a linearisation there is no linear field
   strength. Clause (b) is unexamined.
   *3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice): answered. H4 is CLOSED (data), given 𝒦 (§3.1), so it leaves this list.*
3. **Spin-two multiplets beyond BDGH (H7).** Massive or higher-derivative Pati–Salam-charged spin two. Low value: the
   observed graviton is massless and neutral.
   *28 Oct: that reason does not bear on these multiplets; see §2.2's 28 Oct note for the refereed grades.*
   *29 Oct (Test FPS): σ's Fierz–Pauli branch is CLOSED (tested), and the massive charged towers are MODEL-BUILDING.
   What stays untested is higher-derivative and non-local PS-charged spin two (§2.2, 29 Oct note).*
   *3 Nov (doors H4/H7 note): answered. H7 splits into H7a, CLOSED (theorem), given 𝒦, and H7b, MODEL-BUILDING (§3.1), so it leaves this list.*
4. **Other hidden symmetries (H10).** Build K(DE10), or another algebra whose level zero contains so(6,4) without −1
   acting as (−1)^level, in the (6,4) frame. Low prior.
   *9 Nov (`../h10_scoping_2026-11-09/NOTE.md`, refereed): answered, so H10 leaves this list.*
   - *K(DE10)'s gravity line is gl(9), so it loses the frame (LR §2.2).*
   - *T₂,₄,₆ is the only infinite even-form tree.*
   - *Every K-image on the chiral 16 larger than so(6,4) + gl(1) is blind to η.*
   - *H10 is CLOSED (theorem), for the vacuum bit η (§3.1).*
5. **Other unitary representations of SO(6,4) (H8, first way).** A representation-independent reason that the lightest
   K-type needs an unprotected tuning would close it.
   *16 Oct result, propagated 20 Oct (H8N): answered, yes for scalars and no for fermions. The scalar sub-door is
   CLOSED (theorem) and the fermion sub-door OPEN-GENERIC (§3.1), so H8 leaves this list.*
   *28 Oct: the criterion in this item is naturalness. Whether it closes a door is the author's call (obstruction
   audit §0 item 5(c)).*
6. **Non-perturbative spectral quantisation (H17).** Expected wrong sign. *31 Oct: its finite-ensemble and averaged-geometry readings are CLOSED (tested) (Test DE), so H17 leaves this list.*
7. **A non-energetic sector selection (H22†).** The one door where the record has a working ingredient (the W_B sector
   holds D5 metastably) but no principle. *15 Oct: screened and moved to model building; it now belongs to the list
   "Open only as declared input" below (§8).*
8. **Door 0.** *16 Oct:* its one concrete candidate, causal fermion systems, is CLOSED (tested) (`../door0_cfs_2026-10-16/NOTE.md`);
   the door stays open only generically, for frameworks not yet named.

Open only as declared input: the ground every surviving option stands on.
- the separated reading (H3, H6), including a gauge group taken from another theory;
- a bosonic vacuum term not induced by fermions (H13; RS open problem (b)), and with it H21;
- free orbifold parities (H19), and W_B as a declared sector (H22†);
- elementary kinetic normalisations, criticality and boundary data (H23), and isometry-free higher-dimensional gauge
  fields (H11†).
- PS-charged spin-two content (H7b), as declared fields with declared masses (*3 Nov*, doors H4/H7 note).

Closed only by an argument, an unrefereed lemma, or a premise:
- H9, GR's own mechanism applied to matter (KG §K2(b), for the Σ sector); *15 Oct: now closed by a theorem (H9N)*;
- H14, through the unrefereed partner-slope lemma; *28 Oct: refereed on 25 Oct, so H14 is CLOSED (theorem)*;
- H6, through H7's physical theorems, whose door is untested; *3 Nov: H6's second way now closes given 𝒦 (Lemma G) and given H0b and H2 (Lemma F), without H7's dynamical premises.*
- H15, through scans and ASA's assessment of RS open problem (a). *29 Oct: for the Y¹⁴ trace, also through the
  indefinite-trace lemma (refereed), within its conditions (§9.1 items 1–2).*
- H3's non-local rules (*24 Oct*), through the door H3 note's Proposition 1, refereed only there, and through H5, a
  premise for SU(2)_R (via LR parity) and B−L.
- H4 and H7a (*3 Nov*): H4 through the door H3 note's Proposition 1(c), Lemma W and C2; H7a through Lemmas G and F. Both lemmas are refereed only in the doors H4/H7 note (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).

These are the places where a proof, or a counterexample, would change the map most.

### 3.3 Closed by observation or consistency

- H0a and H0b (health; GW170817).
- H5 for SU(3)_c and SU(2)_L, and through LR parity for SU(2)_R. *28 Oct: for SU(2)_R this is consistency with 𝒦3
  (= SPEC K1), a premise, as §3.2 says (obstruction audit §4 item 5).*
- H3's non-local rules (*24 Oct*): they reduce to H5 (door H3 note, Q2), so they close with it.
- H4 (*3 Nov*): it reduces to H5 (doors H4/H7 note), so it closes with it, as H3's non-local rules do.
- H18 (the physical hierarchy).
- H1 and H2 close because dropping them loses 𝒦 or leads back into NG-G3.

## 4. The pattern: what bears on the dynamics is global, discrete, signature-specific, or at a boundary

**Criterion.** The list collects the record's positive results that bear on the dynamics: what any dynamics may be,
must contain, or can do. That includes results that come from the kinematics but constrain the dynamics. Generic
results are marked as such (the 7 Oct genericity screen).

**The observation [I].** Each such result is global, discrete, signature-specific, or set at a boundary.

1. **Global consequences of the ℤ₂ gluing.**
   - The gluing G_F is part of 𝒦 (𝒦6). It is the one link between the frame bundle and the Pati–Salam bundle that the
     zero centraliser allows (`prop:spinps`; CGB §4 item 1).
   - What bears on the dynamics is global. Perturbatively nothing changes; what differs is which backgrounds, fluxes,
     line operators and defects exist (RS after `prop:spinps-fields`). Its consequences:
     - fermions exist on every oriented four-manifold, with a Pati–Salam flux on non-spin ones (`prop:spinps-exist`);
     - ℤ₂ strings form at the Pati–Salam breaking (`cor:spinps-strings`);
     - strict K2 filters the completions (K2N; GBM §4);
     - the elementary breaking Higgs is the (10,1,3) or larger (K2N-G2). This is prior art: Martin 1992,
       hep-ph/9207218 (GBM §0 item 4).
2. **A holonomy sector: W_B = exp(4πiY).**
   - It is the unique colour-separating torus holonomy that keeps a Higgs zero mode (`prop:chargebit`).
   - On the cone it makes the SM orbit the unique zero-mode vacuum orbit and removes the leptoquark (TOP §0 item 2).
   - Under the spectral link it holds D5 metastably (Test S-nu, OVERLAP).
3. **A signature-specific evasion: BPST.** The naturality obstruction is Lorentzian. In Euclidean signature the
   self-dual Levi-Civita connection is a natural compact connection with a linear field strength (LN Prop. E).
4. **Boundary data and criticality.**
   - The only Schur-concave fermion functional found is a boundary term, the chiral bag (`rem:boundaries`).
   - The one magnitude fit that passed sharply is Planck-scale criticality: Test M at M̄_Pl, inside the
     theory-tolerance window by 0.005 decades and outside the experimental window (PBM l.323–327). It is generic: it
     takes from the fibre only the Pati–Salam group, LR parity and g_L = g_R (RS `app:completions`).
   - The record's "division of labour" assigns the magnitudes to Planck-scale boundary conditions (DIAGNOSIS §4;
     START_HERE).
5. **Discrete selections.**
   - The (6,4) sector of the soldering forces PS × D in every vacuum found without a barrier (44/44, 256/256), and in
     89 % of general potentials with the barrier that vacuum existence usually needs. In the soldering's own words,
     "gravity's indefinite form may fix the sector, but it may not appear in a kinetic term" (SOL §4).
   - The vacuum datum is one bit, technically natural (`cor:onebit`).
   - Kinematic consequences, generic: the time reflection and parity act on the fibre as LR parity (`prop:parity`; TD
     §0 item 4; Test TT EXIT N). LR parity, SM data and running give m_R = 4.52 × 10¹³ GeV (Test LR,
     `SR/RESULTS_2026-09-24_adjoint_parity_tests.md`), which a generic exact-parity LR model also gets (GBM B7.1).
     *28 Oct: in one-step breaking; see SPEC J2's 28 Oct note.*

**By contrast.** No local, continuous, Lorentzian mechanism tested has derived a number or the vacuum datum. That
covers connections natural in the metric, dynamics of the fibre's group, fermion-induced vacuum functionals, and the
compositeness relations (§1.4).
- The one healthy, bundle-specific field theory found, the soldering, is local, continuous and Lorentzian. What it
  supplies is a discrete selection of the breaking pattern, and it derives no number.
- The declared-input completions (leptogenesis, M-Σ) pass as generic LR-PS physics. They test declared inputs, not
  dynamics from the bundle (RS `app:completions`; the 7 Oct screen).

**Caveats.**
- **Nothing on the list selects the vacuum.**
  - Topology projects and never selects (TOP §0 items 2–3).
  - The charge bit survives every canonical holonomy, flux and orbifold parity that keeps the Higgs
    (`prop:chargebit`, `prop:orbifold-lift`).
  - The energies tested never pick W_B (TOP §4).
  - W_B's ℤ₃ needs the complex structure J, so the colour half of D5 enters as topology (`rem:elementary`).
- **Nothing on the list lowers the input count.**
  - Option 2, the vacuum as a sector, turns an assumption into a topological initial condition: a different kind of
    input, not fewer (ODS §0).
  - Options 1 (criticality) and 2 exclude each other as formulated. The multiple-point fits need four-dimensional
    Pati–Salam running up to about 10¹⁷ GeV, while W_B breaks SU(4) at about 10¹³–10¹⁴ GeV (ODS §0).
- **Each positive is weaker than it looks.**
  - The BPST evasion gives su(2)₊ in Euclidean signature only, where the type is not Pati–Salam (`prop:compact`), and
    the geometric Lorentzian slice is never the limit of a convergent family (ST §0).
  - The criticality pass is mostly the SM's own near-criticality, and generic.
  - The chiral bag is area-suppressed and not physical.
- **It is a pattern among the routes tested, not a theorem**, as RS `sec:structural` says of its own classes. It may
  reflect what was computable: local continuous dynamics was tested most. BS §4.2(a) drew the same observation on 28
  Sep, for string compactifications.

**What it suggests [I], and no more.** If a new dynamics keeps 𝒦, the record's evidence points to one in which:
- the vacuum orbit is fixed through discrete or global data (sectors, central quotients, holonomy classes, boundary
  data) or through a sign that a non-fermion-induced bosonic term supplies;
- the choice is made by a principle that is neither a fermion-induced functional nor the vacuum energy over sectors
  computed so far;
- the fibre's indefinite form fixes a sector without entering a kinetic term.

The record has examined the ingredients of such a theory (W_B, the soldering's sector, Planck boundaries), but not a
principle that weights them (§3.2 item 7).

## 5. What the blueprint asks of a new framework [I]

1. **Name the door.** For each target (Tg, Tv, Tm), say which hypothesis of §1.3 the framework drops, and check §3.1.
   - Through a THEOREM part, a framework that names none is inside the no-go.
   - Through the other parts, it is where the record's evidence says it will fail.
   - Remember corollary (iii): one dropped hypothesis passes one part, not a whole route.
2. **Pass the record's screens before building:**
   - `SPEC.md` R1–R5, five of BS's six questions, with Q4 (Habit A) kept beside them;
   - the 7 Oct genericity screen and the 14 Oct screens S1–S5;
   - and check the record first.
3. **Carry strict K2** (`SPEC.md` K2). It excludes supersymmetry, the gravitino and gauge-neutral fermions at every
   mass. Together with J2 and a stable vacuum it leaves no known string class; the k ≥ 4 heterotic class is unbuilt,
   and its K2 status is unknown.
   *16 Oct result, propagated 20 Oct (HLC): that status is now settled. Strict K2 excludes level 4, and the class is
   open only through diagonal breaking at odd levels and still unbuilt (§2.5, §8).*
4. **Supply what no door supplies yet.** On the evidence of §3–§4, at least one of:
   - a reason for the sign that selects the product orbit, from a bosonic term the fermions do not induce (RS open
     problem (b));
   - a principle that selects a global sector without minimising an energy (H22†; none among the seven classes
     screened 14–15 Oct, §8);
   - a redundancy that removes matter's V₋ ghosts while keeping the Higgs mechanism (H9), against KG's argument
     (*15 Oct: no GR-type redundancy exists, by H9N's Theorem 3; a declared deletion is the separated reading*).
5. **Kill conditions** that a framework inherits from the record:
   - a superpartner, gravitino or gauge-neutral fermion at any mass falsifies strict K2;
   - proton decay at Hyper-K's reach separates reading N's exact baryon number from the SO(10)-type completions;
   - any relation it implies among measured quantities is checked against data first (R3).

## 6. Limits

- No result was re-derived or re-run here. Each status in §3 reads the record's verdicts and the files cited. The
  algebra of the referee's light-cone example (§2.1) was checked by hand.
- The partner-slope lemma (H14, H14′) is unrefereed, and its checks sit outside the repo (OPT §4 step 2). *28 Oct:
  refereed on 25 Oct, with its scripts in `../partner_slope_lemma_2026-10-25/`.*
- The [I] steps are unchecked by anyone but this note and its referee:
  - the "any other way" step in NG-G2;
  - the semi-definite step in NG-G3;
  - the light-cone analysis and its H5 question (§2.1);
  - H4's clause analysis; *3 Nov: checked and refereed in the doors H4/H7 note (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).*
  - the door statuses and the counting of §3.
- ASA's inferences (ASA-A4, A7, A10, A11) are marked where used; ASA is an unrefereed survey (ASA §5).
- [L] items rest on the record's own checks: BDGH, Weinberg–Witten, Coleman–Mandula, Cline–Jeon–Moore, Morita,
  Martin, KN06, KNV18, EHTW.
- GBM's identification of the majorant coset with the N = 4 scalar-manifold factor is a stated side result. The
  separate bound on gaugings (dimension at most 10) is recalled from memory and unverified (GBM §1).
- The record's pattern statements (RS `sec:structural`; BS §6) stay patterns here. The assembly does not upgrade them.
- Restatement labels are cited, not line numbers, because another session may edit that file.

## 7. Referee and dispositions

One independent referee (a fresh subagent) read both files and the cited record on 14 Oct and wrote
`working/referee.txt`: 4 MUST-FIX, 8 SHOULD-FIX and 5 MINOR findings. It also verified more than 50 citations and
numbers, listed at the end of its report. Every finding was checked against the record before it was applied.

| # | finding | disposition |
|---|---|---|
| 1 | NG-V4/H21: homogeneity under the gauge group is empty; D5 is a choice of orbit, which PS-invariant potentials can make (A2W F4) | Accepted. H21 is restated as "the fibre's geometry alone", and NG-V4 as BY14 O7's theorem with A2W F4's restriction. Tv now names the orbit. The H21 door leads into H0b, H13, H19 and H22†; "necessary" is withdrawn. §0, §4 and §5 are rephrased. |
| 2 | the [I] that Theorem D extends to non-local rules is false for light-cone kernels; H3 already forces locality | Accepted, and the algebra checked: the de Donder vector shifts by □ξ, which the Pauli–Jordan function annihilates. §2.1 now gives the precise statement: closed for coefficient functions and causal kernels in class B; open for acausal light-cone kernels, which do not respond to vacuum waves. The sub-door is defined as H3 without open-embedding functoriality. It stays UNTESTED, and §3.2 item 1 is revised. |
| 3 | H14′ is closed while H14 holds; the radial-vev [I] contradicts ASA §4.2(b); H6 runs into H7 | Accepted. H14 and H14′ are tied to the lock and the lemma parts. The H14′ row is MODEL-BUILDING jointly with H14 dropped. The radial-vev claim is replaced by ASA's first-order-type minimum. The H6 row reads "given H7", and corollary (iii) says that dropping a hypothesis is necessary, not sufficient. |
| 4 | the corollary's "must" is applied to PATTERN parts | Accepted. The corollary is split into (i) "must" for THEOREM parts and (ii) "expected" for LEMMA, COMPUTED and PATTERN parts; §0 item 1 and §5 item 1 match. NG-M1 is now labelled COMPUTED. |
| 5 | four statuses (H19, H15, H3 extra structure, H8) and the counts | Accepted. H19 → MODEL-BUILDING; H15 → CLOSED (tested); boundary data and holography moved to the independent-connection row; the H8 row now names the untested representations. The recount matches the referee's (3/3/8, 7, 2, 6, 1). |
| 6 | ASA's inferences (A4, A7, A11) relabelled [R] | Accepted: they are marked as ASA inferences, and H15's status names RS open problem (a) as open. |
| 7 | "one family" missing from H15 and from the f₀ lock | Accepted: added to both. |
| 8 | novelty: "keeps that split" is inaccurate; A2W F4 and BS §4.2(a) are missed precedents | Accepted. §1.5 now cites A2W F4 as the method's precedent and BS §4.2(a) as the pattern's, lists the upgrades against RS, and narrows the novelty claim. |
| 9 | label collisions (G2, G4, V1–V5, T1–T3, S1) | Accepted. The no-go parts are NG-*, the targets Tg/Tv/Tm, and external labels carry prefixes (K2N-G2, KS-G4, ASA-T*, A2W-*, Test T4); SPEC.md matches. |
| 10 | the pattern mixes in kinematics, includes Test M but not the other declared-input passes, and its contrast overreaches | Accepted with one reframing. The ℤ₂ gluing stays on the list, since the brief names it, but as "the gluing's global consequences for the dynamics", with the gluing itself placed in 𝒦6. Parity and m_R are marked kinematic and generic. Test M is marked generic, and the declared-input passes are discussed. The contrast now reads "has derived a number or the vacuum datum", and names the soldering (with the 89 % figure). |
| 11 | strict K2 overstated in NOTE; SPEC omits the k ≥ 4 heterotic class | Accepted: NOTE §2.5 and §5 item 3 are reworded, and SPEC K2 lists the k ≥ 4 class as OPEN but EMPTY, K2 status unknown. |
| 12 | H8's "expected closed" not supported | Accepted: now UNTESTED, with no expectation, and §3.2 item 5 says what would close it. |
| 13 | citation precision (a)–(j) | Accepted, all ten: OPT §1.3 for "never global minimum"; P2 l.17–24 and l.315–336; A11 in §2.6; "in-class"; c₁ = 2 × 10⁻⁹; two scans of 90 000; "index zero" analytic; 13/13 is the check script's tally; the boundary-data grades; the N = 4 bound. |
| 14 | the [I] steps in NG-G2, NG-G3, H4 and H7 | Accepted. NG-G2's argument is written out; NG-G3 cites complete reducibility and says "indefinite (or negative semi-definite)"; H4 is split into clauses (a) and (b); H7's supersymmetry sentence is replaced by the R-singlet remark. |
| 15 | wording in NG-V1 and the H18 door | Accepted: the doublet statement is the φ² term about φ = 0; "compact or of bounded geometry"; completely monotone cutoffs in extension (ii); H18 reads "the regime where CCvS report a local minimum". |
| 16 | H9 generalises KG's Σ argument to all bosons | Accepted: restricted to the Σ sector, with P3 C1 for the vectors, a removal that goes through a majorant. |
| 17 | SPEC details (R1 dates, adoption traceability, J7 caveat, "six questions") | Accepted, all four (SPEC.md §0, §2 J7, §3; NOTE §5 item 2). |

## 8. Status after the follow-ups (15 Oct)

*Added 15 Oct by the session that commissioned this note. It consolidates the work that followed the blueprint; the
places it changed above are marked "15 Oct". Aliases: DC = `../double_copy_scoping_2026-10/NOTE.md`;
DN = `../door_h22_sector_selection_2026-10/NOTE.md`; CSP = `../door_h22_g_cs_parity_2026-10-15/NOTE.md`;
NGE = `../ng_v5_sector_energetics_2026-10-15/NOTE.md`; DIP2 = `../joint_package_k2_2026-10-15/NOTE.md`;
H9N = `../door_h9_redundancy_2026-10-15/NOTE.md`. Every note
named here was refereed and its dispositions applied.*

**What followed, in order.**

| work | verdict | what it settles | commit |
|---|---|---|---|
| DC, the double copy against the copy problem (14 Oct) | CLOSED | colour–kinematics duality is agnostic to the colour group; the fat graviton's form is DeWitt at λ = 0, (7,3); the (6,4) form is the dilaton-free graviton's; the majorant coset is a double-copy scalar manifold (N=4 SYM ⊗ 8D Yang–Mills reduced) | 2f035ec |
| DN, door H22† (14–15 Oct) | MODEL-BUILDING | no principle among seven classes selects W_B without presupposing the SM or declaring the sector; the interpolation identity t(W_B) = ¾ t(D) puts every one-loop sector functional at W_B on the segment ¼F(trivial) + ¾F(D); the maximum-entropy holonomy ranks W_B 12th of 16 | 99aed58 |
| CSP, sub-case (g) of H22† (15 Oct) | CLOSED for K = L(3,1) | exact parity forbids no sector; the induced θ is not the factor's CS(ρ); the bulk content cannot induce the term. The S⁵/ℤ₃ variant is untested | 99aed58 |
| NGE, NG-V5† with the condensate (15 Oct) | NO WINDOW | tree level plus one loop never makes W_B the global minimum (0 of 2016 cases at Test S-nu's carriers, none at Test S-nu-T's); the cone's depth ratio V₂/V₁ = 4 puts the tree level on the same identity. Reopening needs bulk fields in the 6 or 10 of SU(4), a non-spectral tree potential, or a different tip content | 99aed58 |
| DIP2, the declared inputs together under strict K2 (15 Oct) | consistent; nothing bundle-specific | packages B (triplet content, M_WR = m_R) and A1 (W_B cone, M_WR = 1.18–2.32e13 GeV) pass every condition; the only output beyond generic LR-PS is DIP's null, NCG-shared, fragile no-proton-decay item. Two per-form questions (A2-S with its own sign, A2-X at the link masses) are left unrun by recommendation; the author may decide otherwise | a1b2823 |
| Martin 1992 (15 Oct) | prior art, cited | the forced triplet content (K2N-G2) is Martin's criterion for gauged R-parity; K2′ adds only gauged matter parity. The restatement cites it (`restatement_paper/checks/martin_citation_2026-10-15_apply.py`, QA 12/12) and the K2 screen note has a 15 Oct addendum | 6efa277 |
| H9N, door H9 (15 Oct) | CLOSED (theorem) | the norm sign σθ of a finite so(6,4) multiplet is a central gauge element (q = 4 even), so no pure-gauge state lies inside a scalar multiplet: GR's mechanism cannot be copied for matter; KG's dichotomy derived from the Higgs bilinears' θ-parity, both Higgs fields healthy only for declared opposite multiplet signs; deletion is the separated reading | uncommitted at writing |

*28 Oct (obstruction audit §3 item 4): the interpolation identity of the DN row holds for content in the SU(4)
representations 1, 4, 4̄ and 15 (and 20, 20̄, 20″), as DN states (DN l.443–447). "Every one-loop sector functional" means
for that content; it fails for the 6, the 10 and the (10,1,3).*

**The three requirements of §5 item 4, as of 15 Oct.**
1. *A reason for the orbit-selecting sign from a bosonic term the fermions do not induce (H13).* Open only as declared
   input; no candidate source in sight.
2. *A non-energetic selection of a sector (H22†).* Closed for the content tested (Test S's cone content on L(3,1)):
   no principle, and no energetics either. The sector is a declared initial condition, robustly held (Test S-nu-T,
   EDGE-ROBUST). A framework that wants it underived must weight sectors by something that sees V₊ or the 10 and is not
   an energy (DN §3.3); nothing of that kind is known.
   *28 Oct (obstruction audit §0 item 5(a), §3 item 3): "robustly held" was computed with an elementary bulk X_R and
   X_L (NGE l.147–149). That reaches strict K2 only through DN's [I] carry-over to the constrained cone, while NAS §1
   holds the cone excluded. "Sees V₊ or the 10" is the phrasing DN withdrew after its referee (DN l.784, rephrased at
   l.535–542).*
3. *A redundancy that removes matter's V₋ ghosts while keeping the Higgs mechanism (H9).* Closed by a theorem on
   15 Oct (H9N, refereed). The norm sign of a finite so(6,4) multiplet is a central gauge element (q = 4 is even), so no
   pure-gauge state lies inside a scalar multiplet, and GR's own mechanism cannot be copied for matter. What remains is
   deletion with declared structure, which is the separated reading. The two Higgs fields sit on opposite sides of the
   fibre's sign, so both are healthy only for declared, opposite multiplet signs.

   With H9 closed, each of the three requirements is either closed or open only as declared input. The one bundle-specific
   way left for so(6,4) to act on matter linearly and healthily is H8's first door: infinitely many fields (unitary
   representations of SO(6,4) other than the minimal one, untested).
   *16 Oct result, propagated 20 Oct (`../door_h8_unitary_reps_2026-10/NOTE.md`, refereed): that door is now closed
   for the Higgs fields and generic for the family. Each way for so(6,4) to act on matter linearly and healthily is
   then closed or generic, and the separated reading stands as the record's answer.*
   *28 Oct: "closed for the Higgs fields" is by §3.2 item 5's naturalness criterion; the author's call (obstruction
   audit §0 item 5(c)).*

**The global form.** `SPEC.md` adopted strict K2 provisionally, on the commissioning session's instruction; asked on
15 Oct, the author chose to leave the choice between K2 and K2′ open, and **on 16 Oct the author decided to keep
strict K2** (SPEC §0). The physics is settled either way: K2′ is Martin's gauged
matter parity and carries nothing specific to the bundle (GBM §3).

**Still open, all with low priors or by choice.**
- Untested doors: H3's non-local rules, H4, H7, H10, H17. Door 0's causal fermion systems were read on 16 Oct and
  are CLOSED (tested) (`../door0_cfs_2026-10-16/NOTE.md`); door 0 is now OPEN-GENERIC.
  *24 Oct: H3's non-local rules are CLOSED (data), given 𝒦 (`../door_h3_nonlocal_2026-10/NOTE.md`); the untested doors
  are H4, H7, H10 and H17.* *31 Oct: H4, H7 and H10 (H17's tested readings are CLOSED (tested), Test DE).* *3 Nov: H10 only; H4 and H7 are graded (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).* *9 Nov: none. H10 is CLOSED (theorem), for the vacuum bit η (`../h10_scoping_2026-11-09/NOTE.md`).*
- H8 (other unitary representations of SO(6,4)): UNTESTED in the table's sense, with what would close it in §3.2.
  *16 Oct result, propagated 20 Oct: no longer open. CLOSED (theorem) for scalar matter, OPEN-GENERIC for the
  fermion residue (`../door_h8_unitary_reps_2026-10/NOTE.md` §0, §6; refereed); §3.1 splits the row into three
  sub-doors.*
  *28 Oct: the scalar closure is by naturalness; see §3.2 item 5's 28 Oct note.*
- Results closed only by an argument or an unrefereed lemma: H14 (the partner-slope lemma, still unrefereed; OPT
  step 2), H6 and H15 (§3.2). H9 is now closed by a theorem (H9N). *28 Oct: the lemma was refereed on 25 Oct, and H14
  is CLOSED (theorem).*
- Outside the doors: the higher-level (k ≥ 4) heterotic feasibility count (the one string class not closed; about
  10 %); gauged D-parity's Ω₅ anomaly (GBM B7.1); the S⁵/ℤ₃ variant of (g); DIP2's two per-form questions.
  *16 Oct result, propagated 20 Oct: the heterotic count is done (`../heterotic_level4_count_2026-10/NOTE.md` §0,
  §3–§6; refereed, and the referee's F13 reversed the first draft's CLOSED). **FEASIBLE, narrowly, only through
  diagonal breaking.** Strict K2 forces the total SU(4) level odd in every construction, and with left–right parity
  every level (a level-matching theorem), so the record's level 4 is excluded. At odd levels the orbifold-point
  realisations checked give h(10,1,3) ≥ 9/8; breaking products to the diagonal reaches 23/24 at levels (5; 5, 5), with
  parent central charge 19 of 22. Nothing has been built, so the class stays open but empty.*

**Reading.** Every follow-up tightened the map rather than opening a door. The pattern of §4 holds on all of it: what
bears on the dynamics beyond the kinematics is global or discrete, and none of it selects the vacuum or lowers the
input count.

## 9. The search closed (29 Oct)

*Added 29 Oct at the author's decision: after the 28 Oct results the author asked for a record turn that closes the
search for the dynamics. Nothing was computed for this section. Every statement is cited, and the steps added here are
marked [I]. An independent referee read the first draft of the turn against its sources
(`working/referee_closure_2026-10-29.txt`: 8 MUST-FIX, 11 SHOULD-FIX and 25 MINOR items, all accepted); §9.5 gives the
dispositions. Aliases (paths from this folder): OA = `../obstruction_audit_2026-10-28/NOTE.md`;
NC = `../necessary_conditions_2026-10-28/NOTE.md`; HG = `../heterotic_gate_2026-10-28/NOTE.md`;
ITL = `../indefinite_trace_lemma_2026-10-28/NOTE.md`; O14 = `../csdr_o14_2026-10/NOTE.md`;
LR = `../dynamics_last_round_2026-10-27/NOTE.md`; NAS = `../nonadditive_spectral_2026-10/NOTE.md`;
VBL = `../vacuum_bit_loop_2026-10/`; SU16 = `../vacuum_su16_exchange_2026-10/NOTE.md`;
HLC = `../heterotic_level4_count_2026-10/NOTE.md`; RO = `../rankone_orientation_2026-10/NOTE.md`;
BT = `../bidoublet_tilt_2026-10/NOTE.md`.*

**What is closed.** The search for a dynamics that sets the vacuum bit, and with it lowers the input count, from the
bundle or from a known framework added to it, without the answer being declared. It is closed by the author's
decision, not by a new theorem. The evidence is §§1–8 as the obstruction audit corrected them, and the 28 Oct notes
(§9.1).
- The theorems close what they claim (OA §0 item 1).
- Most of the closing, though, is done by the success criterion, which is a set of premises and screens (strict K2,
  J2, R5, the genericity screen S4). Under them the open target is narrow but not empty (OA §0 item 6).
- Every route still named is model building, generic, low-prior or unbuilt (§9.3).

**What stays.**
- The kinematic layer 𝒦, and the papers that state it.
- The declared inputs (RS Conclusion (i)–(vii)) as the record's account of what is declared.
- A framework not yet named (door 0, OPEN-GENERIC). `SPEC.md` and §9.2 are its entry test.
- The door counts, unchanged: closed 15 (theorem 6, data 4, tested 5), MODEL-BUILDING 9, OPEN-GENERIC 4, UNTESTED 4
  (§0 item 3, 28 Oct note). If question (c) of §9.3 is answered no: closed 14 (theorem 5) and OPEN-GENERIC 5. *31 Oct: closed 17 (theorem 7, data 4, tested 6), MODEL-BUILDING 8, OPEN-GENERIC 4, UNTESTED 3 (§3.1, the 31 Oct update); if question (c) is answered no, closed 16 (theorem 6) and OPEN-GENERIC 5.* *3 Nov: closed 19 (theorem 8, data 5, tested 6), MODEL-BUILDING 9, OPEN-GENERIC 4, UNTESTED 1, out of 33 rows (§3.1, the 3 Nov update); if question (c) is answered no, closed 18 (theorem 7) and OPEN-GENERIC 5.*

### 9.1 Why: three obstructions

1. **Blindness.** The bit chooses between orbits, and it is the sign of a coupling, η_eff (NC N2–N3). That coefficient
   is Pati–Salam-invariant, so PS-invariant potentials can make the choice (§7, row 1; A2W F4). What does not see the
   bit is dynamics whose data are invariant under the accidental U(8), which maps D5 to its rank-one competitors, and
   principles that act through symmetry transformations.
   - Functionals of spec D_F are U(8)-invariant under NAS Fact 1's conditions (Dirac blocks off, constant fields, no
     PS gauge background), so on the strict-K2 linear arena they give no η_eff (NAS §2.1). On the cone a
     U(8)-invariant Li sign alone would select D5, so there the matter turns on the author's question (a) (§9.3).
   - ITL §2(a)–(c) extends Fact 1 to every PS-invariant weight: complex, non-Hermitian, or operator-valued on a
     commuting extra factor whose spectrum has either sign. So, at tree level on that arena (φ = 0, constant fields,
     no gauge background), no Y¹⁴ trace over a separate factor gives η_eff, for any definition in ITL §2(b)'s class
     (ITL §4, horn 2). A trace on the fibre's own spinor module is the charged graviton, closed given H7 (ITL §4,
     horn 1; H6). Fact 1 fails for functionals built from the PS generators (ITL §2(b)). *31 Oct (Test PSG, `../untested_corners_2026-10-31/NOTE.md` §2): that class was tested. Its principled member, the gauge sector's own trace, needs opposite signs of its weight for η and for the Li sign, for the cutoffs tested (the vector-supertrace lock); the wider generator-insertion class selects D5 only through declared quartic combinations (MODEL-BUILDING).*
   - Bulk terms in |Ψ|² on N are blind, since its Killing spinors are pointwise orthonormal (NC §2.2). Current–current
     bulk terms see the orbit with a declared sign, which is MODEL-BUILDING (OA §3 item 7). The Sp(16) gauge–Higgs tree
     potential is a U(8) moment map, and blind (NC §2.3). De Sitter and gravitational effects see the norm only
     (NC N5).
   - Frames, observers and relational observables act within orbits (LR §2.3, the orbit-blindness lemma; NC N3).
     Invariant measures weight orbits by their volume, which anti-selects D5 (LR §2.3, after Michel).
   - CSDR over N: on S⁵ × S³ the vacua are degenerate and blind to the bit; on N the family's twist removes the
     carrier (O14 §0).
2. **Sign, where the dynamics does see the orbit.**
   - Fermion-induced functionals with a ghost-free cutoff prefer the spread. A rank-one preference needs π_f < 0 below
     2m_R, a gauge ghost (`thm:lock`, `prop:schur`). *(30 Oct, spectral-action audit: at φ = 0, in flat space with constant fields.)* *(31 Oct, untested-corners note, refereed: the same holds for the Majorana field's own form factor π_H, by an exact identity for every cutoff; and at a stationary D5 the 56 partners of the linear arena have a negative Euclidean kernel below 2m_R for every admissible cutoff, whatever holds the radius, when the trace carries all the H-dependence apart from functions of tr HH† (the partner lock).)*
     - ITL §2(d) extends the lock beyond a₄, to extra spectral factors of either sign, through an effective cutoff. It
       does so within its conditions (S4)–(S6): weights trivial on the 4D factor, a regulator that is a function of
       the total D², a finite effective cutoff, and a real trace. For a Y¹⁴ trace the finite cutoff needs a fibre
       regularisation, since the bare (6,4) vertical density is infinite.
     - Split and product regularisations escape `thm:lock` itself. The sign is then the regulator's shape, a choice
       (ITL §3.1, B4).
   - D-terms and moment maps prefer the polystable orbit (Kempf–Ness; NC N5). Thermal gauge masses see the orbit, at
     order g²T², with the colour-breaking sign (OA §3 item 7, correcting NC N5).
   - Bosonic loops lean η_eff toward D5 in the mass-independent reading. The total one-loop tilt there is POSITIVE
     (0.06–0.17 b, carried by the gauge sector; RO), and the bidoublet's part, 1–7 % of b, has that sign for every
     positive regulator (BT). Under a positive momentum cutoff the total is −0.377. *14 Nov (record update): −0.377 is in RO's raw units (b = 0.4365), i.e. about −0.86 b at w = M_N and −10.4 b at w = m_R (boson_channel_tests_2026-10-31/frontier_survey/REPORT.txt §8 and §10, referee M1); crux.tex l.2677 carries the corrected figure.* So the orientation's sign is reading
     dependent and small, and the Li sign and the light doublet stay declared (OA §0 item 4 and §3 item 1, which
     correct NC N4 and NC §0's "almost every dynamics ... prefers the democratic one").
3. **Rigidity and depth.**
   - Among the structures tested, the one that gives the right sign is attractive adjoint exchange [I, NC §1], and it
     has been declared in every instance (H13; RS open problem (b)).
     - NC's "sign-free" alignment by a heavy (1,1,3) is Test J's result for the product-form precursor X ≅ (4,1,2),
       which strict K2 excludes.
     - On the strict-K2 linear arena an exchange of a (1,1,3) alone is colour-blind and needs a declared double trace
       (OA §0 item 4).
   - Rigidity without supersymmetry.
     - Strict K2 excludes N = 1 supersymmetry, and of PS-charged supersymmetry it leaves only N = 8, which is
       non-chiral (NC §2.4, as OA l.244–247 corrects it).
     - Total asymptotic freedom fails: with the triplet carrier, b_SU(2)L = b_SU(2)R = −11/3, in NC's convention where
       b > 0 is asymptotically free (NC §2.1).
     - In known physics that leaves odd-level heterotic strings (HLC; NC §3), and OA's twisted-sector G_3221 variant,
       which lies outside HLC's premises and is uncounted and unbuilt (OA §2 (c)). *3 Nov: now counted: GAP5-DEAD under strict K2 (`../gap5_twisted_g3221_2026-11-03/REPORT.txt`).*
   - The heterotic first gate covers one subclass: (−1)^F c orbifolds of a supersymmetric parent at level (5;5,5),
     with the renormalisable tree potential and HLC's level sets (k4 ≤ 5). *3 Nov: the level sets beyond, k4 ≥ 9, are tested by HG-L: HGL-DEAD at weak coupling (§9.3).*
     - Tree level is CLOSED.
     - At one loop, argued with leading-log indicators and not computed, D5 is anti-selected in the generic case. The
       two ways out (a tuning of 10⁻⁶ or finer, or a mixing from the string scale with Δ–Δ̄ F-terms) are model building
       that the leading log does not decide.
     - So the class as a whole is not closed. It is reduced to model building with declared conditions (HG §0, §5;
       refereed twice).
   - Depth. In the uniform exchange class (su(8), su(16) and Q9's family), at tree level with declared tree masses, a
     mass-tuned light top doublet has a vacuum at least as deep as D5 (k_u² ≥ 16Qd; SU16 l.64–69). This is proved in
     that class only; outside it one more declared coupling can lift the obstruction (SU16 l.67; OA §0 item 4).

### 9.2 What a framework would have to supply

NC §1's N1–N8 are unrefereed, and usable as a screen with the audit's corrections (OA §5). They sit beside `SPEC.md`
(K1–K4, J1–J9, R1–R6) as the entry test. With those corrections:
- N1, an internal carrier field for the SM data.
- N2, with one carrier a vacuum bit is unavoidable. As worded, transitivity on the unit sphere holds for the real
  forms; the conclusion is unchanged (OA §3 item 7).
- N3, the bit is set by a coupling (the sign of η_eff), not by a frame.
- N4, as corrected (OA §0 item 4).
  - The Li sign cannot come from a fermion-induced functional in `thm:lock`'s class without a ghost. *31 Oct: nor with the radius held from outside the trace by any function of tr HH†, by the partner lock (untested-corners note §0 item 1), as long as the trace that induces the Majorana kinetic term carries all the other H-dependence (one family, φ = 0, flat ℝ⁴).*
  - η_eff cannot come from a functional of spec D_F under NAS Fact 1's conditions.
  - Bosonic loops give η_eff the right sign in the mass-independent reading (about 0.1 b) and the wrong one under a
    positive momentum cutoff. The Li sign and the light doublet stay declared.
- N5, not from orbit-blind or democratic structure, with the thermal clause corrected as in §9.1 item 2.
- N6, history cannot rescue a saddle. This assumes fixed couplings, so the relaxation of η is untested, at most model
  building (OA §0 item 3). *2 Nov: already scoped on 31 Oct as MODEL-BUILDING, no test (EU I2: `../early_universe_selection_2026-10-31/REPORT.txt` l.41–59; OA gap sweep Part 4).*
- N7, a sector weight must be non-linear in one-loop data, or non-energetic.
  - The ¼/¾ identity behind it holds for the SU(4) content 1, 4, 4̄, 15, 20, 20̄ and 20″, not for the 6, the 10 or the
    (10,1,3).
  - "Sees V₊ or the 10" is wording DN withdrew after its referee (§8's 28 Oct notes).
- N8, no supersymmetric or asymptotically free rigidity under strict K2.
- Still open in the screens (OA §0 item 6):
  - FD axiom 2 conflicts with rigidity target T2;
  - the genericity screen does not name its comparator;
  - R5's two clauses both decide (SPEC R5, 28 Oct note), but BP's MODEL-BUILDING definition still uses only the first,
    and the five loop ideas that stopped at C3 have not been re-screened on the second. *2 Nov: re-screened (`../oa_gap_sweep_2026-11-02/REPORT.txt` Part 3): all CLAUSE2-NONE, grades unchanged.*

### 9.3 What stays open

No item below has a result in the record that lowers the input count. The untested doors are unrated. The rest are
rated model building, generic or low-prior [I; §8; OA §0 item 3; HG §0]. *3 Nov: H4 and H7 are now graded (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice), so the one untested door left is H10, rated low prior (§3.2 item 4). Neither grade lowers the input count.* *9 Nov: H10 is graded too (`../h10_scoping_2026-11-09/NOTE.md`, refereed): CLOSED (theorem), for the vacuum bit η. No untested door is left, and the grade does not lower the input count.*
- **Untested doors** (§3.1, §3.2).
  - H4, non-regular rules; clause (b) is unexamined.
    - *3 Nov: CLOSED (data), given 𝒦. Rules differentiable at η have F⁽¹⁾ = 0 (door H3 note, Prop. 1(c)); clause (b) is redundant for every structure group with a positive Yang–Mills term invariant under the whole group (Lemma W); the rules outside Prop. 1 have no quanta of their own (C2), a closure by definition. H4 leaves this list.*
  - H7, higher-derivative and non-local PS-charged spin two (§2.2, 28 Oct and 29 Oct notes).
    - *29 Oct (Test FPS): until 29 Oct this item read "massive or higher-derivative PS-charged spin two". The massive
      part is now graded. σ's Fierz–Pauli branch is CLOSED (tested; Part V exact), and the towers are MODEL-BUILDING
      (FD §8.4).*
    - *3 Nov: H7 splits. H7a, the record's uses, is CLOSED (theorem), given 𝒦. In a theory whose gauge symmetries are those the record considers with 𝒦 (Diff, TDiff, WTDiff), a compact group acting on h acts trivially, with a vector frame or a scalar time function too (Lemma G); given H0b and H2 the same holds for any dynamics (Lemma F). Graviweak and Fact 2(b) close on H7-free legs; the conformal identification's Coleman–Mandula branch is H8's, on an [I]. H7b, PS-charged spin-two content, is MODEL-BUILDING. Its higher-derivative row is a ghost with Feynman's prescription (H0a), and its fakeon branch is untested for PS-charged spin two and bounded at MODEL-BUILDING. Its non-local row has the creative round's Konstein–Vasiliev candidate, MODEL-BUILDING / CLOSED as a source of numbers (`../creative_round_so10_2026-10-29/NOTE.md` §3.10). H7 leaves this list, and H7b joins the MODEL-BUILDING doors below.*
  - H10, hidden symmetries beyond E10 and T₂,₄,₆ (LR §2.2); low prior.
    - *9 Nov: CLOSED (theorem), for the vacuum bit η (`../h10_scoping_2026-11-09/NOTE.md`, refereed). H10 leaves this
      list.*
      - *With a 4-form or 6-form generator the K-image on the chiral 16 contains su(8,8) or sl(16,C); with 2-forms it
        is so(10,C). Each ties D5 and E.*
      - *Only K-breaking escapes, and it relocates the bit. As dynamics the door is door 0.*
  - H17, non-perturbative spectral quantisation, with the expected sign wrong. Under NAS Fact 1's conditions its
    U(8)-invariant part cannot give η_eff, but that does not close the Li sign (OA §3 item 7). So LR §2.4's proposed
    change to the H17 row is not applied. *31 Oct: Test DE closes H17's finite-ensemble and averaged-geometry readings: CLOSED (tested) (the untested-corners note §1; as registered INCONCLUSIVE, CLOSED with the declared deviation D1), so H17 leaves this list.*
- **The OPEN-GENERIC and MODEL-BUILDING doors** (§3.1).
  - H3's independent connection, H8's fermion towers, H12†, and door 0 with emergence are open only generically. *13 Nov: four upstream frameworks checked (`../upstream_frameworks_check_2026-11-13/NOTE.md`, refereed once): IKKT-type emergence CLOSED under strict K2; a (7,7) Yang–Mills matrix model CLOSED (computed); holography and entanglement OPEN-GENERIC; discrete gravity CLOSED for the families read. No source found.*
  - The nine MODEL-BUILDING doors are open only as declared input. *31 Oct: eight, since H14′ is now CLOSED (theorem).* *3 Nov: nine again, with H7b (doors H4/H7 note).*
- **OA §5's six untested gaps**, each low-prior and cheap: *2 Nov: gaps 1, 2, 3 and 6 are closed by the OA gap sweep (`../oa_gap_sweep_2026-11-02/REPORT.txt`, refereed; none lowers the input count); gap 4 is Test SPS-F; gap 5 stays open.* *3 Nov: gap 5 closed too (GAP5-DEAD, `../gap5_twisted_g3221_2026-11-03/REPORT.txt`).* *3 Nov: gap 4 done too (SPS-F-DEAD with residue, fixed-order branch), so all six are closed.*
  - W_B energetics with bulk fermions in the 36, 56 or 84; *2 Nov: covered by VBL I3-02 and I4-04, MODEL-BUILDING (the 56: sweep Part 1).*
  - the depth ratio for a (1,1,3)-only exchange on the cone, if the cone is admissible; *2 Nov: done (Part 2): with LR parity, unbounded along the light doublet; on C2/C3 without the parity partner, D5 is the tuned global minimum for 2b < c₃ < 4b. MODEL-BUILDING, conditional on (a).*
  - a relaxion-type scan of η; *2 Nov: already scoped, MODEL-BUILDING (EU I2; Part 4).*
  - gauge–Yukawa asymptotic safety with the full (10,1,3); *3 Nov: done (Test SPS-F, `../safe_ps_full_2026-11-02/REPORT.txt`, refereed): SPS-F-DEAD with residue for the fixed-order branch; no input moves.*
  - the twisted-sector G_3221 heterotic variant; *3 Nov: GAP5-DEAD under strict K2 (`../gap5_twisted_g3221_2026-11-03/REPORT.txt`, refereed); see OA §5 item 5's note.*
  - re-screening I1-10, I1-12, I2-03, I2-04 and I2-05 on R5's second clause. *2 Nov: done (Part 3), grades unchanged.*
- **The loop's open seams** (VBL `CLOSED.md`; O11, O13 and O14 have since been resolved or taken up). NC §3 names O1,
  O3, O5 and O17 as the ones with a computation attached. *31 Oct: O8 (H17) has been taken up too: Test DE closes its finite-ensemble and averaged-geometry readings.*
- **The residues of the 28 Oct notes.**
  - ITL:
    - the one-loop U(8)-breaking carriers with per-sector effective cutoffs (not examined); *31 Oct: examined (Test PSC, the untested-corners note §3): no route-B2 per-sector cutoff in the registered family is healthy at D5 (0 of 1396 pairs), so the carriers do not arise there. With per-sector cutoffs the bidoublet's tree fluctuation operator stays affine in ρ_B, but BT's sign theorem also needs it positive, which a sign-changing f_R does not guarantee (PSC part 6a).*
    - B4, a regulator choice;
    - functionals built from the PS generators; *31 Oct: tested (Test PSG, the untested-corners note §2): quadratic members are Li-blind (theorem); the gauge sector's own trace is CLOSED (tested), the vector-supertrace lock; the wider class is MODEL-BUILDING.*
    - definitions of a Y¹⁴ trace that do not reduce to ITL §1 at constant fields; *12 Nov (RR1, `../residue_rundown_2026-11-12/NOTE.md` §1; refereed once): RR1-COVERED with one open sub-item (Li's sign for a fibre-dependent profile on the composite cone, not computed).*
    - H7, for horn 1. *3 Nov: horn 1 closes without H7, given 𝒦 (Lemma G) or given H0b and H2 (Lemma F), under the Clifford compatibility the record states (doors H4/H7 note §3.1).*

    The definability of the (7,7) trace stays open as mathematics. *12 Nov (RR1): it stays open; it cannot reach η_eff on the linear arena while horn 1 and the Kaluza–Klein branch are closed (Lemma U, argued).*
  - HG:
    - the two ways out;
    - the constructions it does not cover: no supersymmetric parent, a g-twisted (10,1,3), and g-twisted fields with
      vevs (HG §2.3);
    - level sets beyond k4 ≤ 5; *3 Nov (Test HG-L, `../heterotic_higher_levels_2026-11-03/REPORT.txt`; refereed,
      accept with corrections, all applied): HGL-DEAD. The Kostant channels pass the Sugawara bound only at k4 ≥ 9
      and k ≥ 5 (Pareto-minimal (9;11,11), (11;9,9), (15;7,7), (39;5,5)). With the Pati–Salam currents present at
      the string scale, no such set matches the gauge couplings at tree level with g_s ≤ 1.5: in the window,
      g_s ≥ 1.518 in every Pati–Salam content and ≥ 1.767 in HG's minimal content. No free-field fixed-algebra
      realisation fits c ≤ 22 either: SU(4)_k4 costs (5/2)k4 + 1/2 ≥ 23. A diagonal-breaking phase below the string
      scale would ease the matching, but the free-field classes that supply one fail c ≤ 22, so only uncovered
      (interacting) constructions remain. Closed at weak coupling; no input moves.*
    - Test HG-1, proposed and not run. Any window it finds is model building. *12 Nov (RR4, `../residue_rundown_2026-11-12/NOTE.md` §4; refereed once): still not run as posed. A reduced arena (Δ, Δ̄, singlet) was run, HG1-PARTIAL: a D5-first window at strong mixing that breaks at 1.1×10¹⁵ to 3.2×10¹⁷ GeV; model building.*
  - O14:
    - N3, MODEL-BUILDING (colour by X69; charge by a declared embedding);
    - larger classical carriers, inferred only;
    - two forms not computed: (10,1,1) ⊗ R³, and N3's natural presentation U(3)/U(2) with its ℤ₃. *12 Nov (RR3, `../residue_rundown_2026-11-12/NOTE.md` §3; refereed once): both computed. The first is DEGENERATE and BLIND, as inferred; the second is BLIND on the charge half untwisted (toy), and UNIQUE only with a declared twist (4 of 26). RR3-CHANGED, in one label only; no grade moves.*

    Its kill 2 (depth) was not reached. *12 Nov (RR3): still not reached; nothing passes kill 1.*
  - The su(16) Gildener–Weinberg race (another session's): run 1 INCOMPLETE, with no NOTE or referee; model building.
- **The author's questions** (OA §0 item 5):
  - (a) is the rank-one cone admissible under strict K2?
  - (b) J2's one-step form;
  - (c) is naturalness a screen? It decides door H8 for scalars.

  And, from START_HERE's paper entries: is option (a) for the vacuum final?

### 9.4 The record lines applied with this section (29 Oct)

- From ITL §6:
  - a dated note on NAS Fact 1 (NAS §2.1);
  - a dated note at BY14's (O8);
  - the H15 row (§3.1) and §3.2's H15 line;
  - START_HERE;
  - for the open problem (a) that §6 names, dated notes at the loop's O9 (`CLOSED.md` and the register).

  Not applied: the two points for RS `rem:lockscope` and open problem (a). They are paper edits and wait for the
  author.
- From O14 §8: VBL `LEDGER.md` (the O14 row; the seed retired), `CLOSED.md` (O14's row and the class-11 CSDR line)
  and the register's X167 and O14 entries.
- Not applied: LR §2.4's proposed H17 row change (§9.3).
- Also:
  - START_HERE: entries for the 25–28 Oct notes and for this closure, and a pointer in "Read in this order";
  - the `current_state` and `spectral_route` packs;
  - a pointer in `SPEC.md` §0 and a dated note under its K2;
  - dated pointers in ITL and O14, and dated notes at the loop's O20;
  - the stale "uncommitted" markers in the headers and file lists of the committed 25–28 Oct notes.

### 9.5 Referee and dispositions

The referee read the first draft of the turn, in all of its files, against the sources
(`working/referee_closure_2026-10-29.txt`). All items are accepted and applied.

| items | disposition |
|---|---|
| M1 (blindness stated for data symmetric under the bundle's group) | §9.1 item 1 names the accidental U(8), and principles acting through symmetry transformations; START_HERE likewise |
| M2 (the thermal clause) | moved to item 2, as OA §3 item 7 corrects it; N5 in §9.2 |
| M3 (Test J's fields) | the heavy (1,1,3) aligns the precursor X ≅ (4,1,2), which strict K2 excludes |
| M4 (the size of the bosonic tilt) | 0.06–0.17 b in total, the bidoublet's 1–7 % right-signed for every positive regulator; N4 keeps "the Li sign and the light doublet stay declared" |
| M5, S6, S11 (the heterotic gate's scope) | the supersymmetric-parent subclass at (5;5,5); one loop argued; the class reduced to model building; HG §2.3's uncovered constructions, k4 ≤ 5 (*3 Nov: k4 ≥ 9 tested, HGL-DEAD*) and Test HG-1 in §9.3; OA's G_3221 variant; a dated note under SPEC K2 |
| M6, m3 (depth) | "the uniform exchange class ... at tree level"; outside it one more declared coupling can lift the obstruction |
| M7, m22 (H17) | Fact 1 closes η_eff, not the Li sign; LR §2.4's row change is not applied, and §9.3 and §9.4 say so |
| M8, S1 (what closes the search) | the author's decision, on the corrected map; OA §0 item 6's reading added |
| S2, S7, S8 (what stays open) | OA §5's six gaps, the OPEN-GENERIC and MODEL-BUILDING doors, and the seams as they stand; "no result in the record that lowers the input count", with the untested doors unrated |
| S3, S4 (the lemma's scope) | the H15 cell, START_HERE, the packs and the BY14 and register notes carry the scoped verdict and (S4)–(S6) |
| S5, S9, S10 (wording of the blindness claims and of N1–N8) | Fact 1's conditions and the cone caveat; \|Ψ\|² terms only; N2's real forms; "in every instance", "among the structures tested" and the B4 escape |
| m1, m2, m4, m5, m9, m12, m14, m18, m23, m25 | applied in §9 as the referee worded them |
| m6, m19 | the "uncommitted" lines in the file lists fixed; dated pointers added in ITL and O14 |
| m7, m8, m13, m16, m24 | the pack's partner-slope line, 0044f8d, "the one-step m_R value", the specialness audit's wording and the refereed-status markers, in START_HERE and the packs |
| m10, m11, m17 | `CLOSED.md`'s class-11 line names which question each grade answers; dated notes at O20 in `CLOSED.md` and the register; the BY14 note names B1–B4 and the product prescription |
| m15 | O14's folder is committed together with this turn (29 Oct), so the references to it resolve on a clean checkout; START_HERE's O14 line says so |
| m20 | a pointer in START_HERE's "Read in this order" |
| m21 | this section |

## Sources

The record files are cited above by alias. The restatement labels used are:
- the fibre and type: `thm:gauge`, `prop:inertia`, `prop:compact`, `prop:unitary`, `prop:sixteen`,
  `prop:hypercharge`, `prop:parity`, `thm:reconstruction`, `prop:lorentzian`;
- the gauge bundle: `prop:centraliser`, `cor:separate`, `prop:holonomy`, `rem:observers`, `sec:gaugeorigin`,
  `rem:elementary`, `mt:separate`;
- the global form: `prop:spinps`, `prop:spinps-exist`, `prop:spinps-fields`, `cor:spinps-strings`;
- the spectral action: `sec:dynamics`, `lem:density`, `prop:notree`, `prop:schur`, `lem:formfactor`, `thm:lock`,
  `rem:lockscope`, `prop:shapes`, `prop:doublet`, `rem:boundaries`;
- the vacuum datum: `thm:commutant`, `rem:families`, `rem:orderone`, `prop:dressing`, `cor:onebit`, `ass:vacuum`,
  `rem:local`, `prop:chargebit`, `prop:orbifold-lift`, `rem:principles`;
- the rest: `sec:structural`, `app:completions`, and the Conclusion's inputs (i)–(vii) and open problems (a)–(d).
