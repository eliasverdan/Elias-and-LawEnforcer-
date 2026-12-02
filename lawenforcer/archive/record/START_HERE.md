# Start here

*Hand-curated orientation, last brought up to date on **2026-11-14**. The
generated [`STATUS.md`](STATUS.md) carries the mechanical state (gate frontier,
artefact hashes, counts); this file carries the story, where each piece of it
lives, and what to read first.*

## What this repository is

The v94 programme tests which structures of the Standard Model follow from the
bundle of pointwise Lorentzian metrics over spacetime. Its fibre is the space of
metrics at a point with the DeWitt metric; the question throughout has been how
much of the Standard Model (gauge algebra, matter, generations, Higgs, vacuum)
that geometry forces, and how much must be put in by hand.

The work ran in four phases. Their records live in different parts of the tree,
and **only the newest phase is active**.

| phase | dates | what it did | where its record lives | state |
|---|---|---|---|---|
| (pre-v94) | Apr–Jun 2026 | versions v67–v93 and papers I–V | the parent folder `../` (outside this repo) | historical |
| **I. Numbered gate programme** | Jun–31 Aug 2026 | pre-registered gates numbered to 761 (529 gate records, 496 of them numbered); foundation reset at Gate 586 (14 Aug), sharpened by Gates 591--593; frontier Gate 761 closed *not evaluable*, Gate 762 never opened | `canon/`, `gates/`, `ledger/`, `scripts/`, `topics/`; the monolith in `paper/`; the 761A/B successor stream in `audits/GATE761*` (31 Aug–7 Sep) | frozen |
| **II. Construction passes** | 7–10 Sep 2026 | repair of the construction (e.g. fibre curvature R = −9, not −36), one selected classical model S2, well-posedness, quantum and matching attempts, prediction and vacuum tests | 586 dated files in `audits/` (287 of them `.md`), grouped into six stages in `context/phase2_construction.md`; working dirs in `tmp/`; `canon/PROGRAMME_STATUS_2026-09-07.md` (through 9 Sep 16:02) and `canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md` | frozen |
| **III. Design critique** | 14 Sep 2026 | whole-programme status and design assessment; the charged-graviton argument | `spectral_route_2026-09/notes/status_report.md`, `design_report.md` | frozen |
| **IV. Spectral route** | 16–27 Sep 2026 | Lorentzian finite spectral triple ("reading A"), SM from a compatible complex structure, dynamical models, independent audit of every dynamical route (22 Sep), the missing-ingredients panels and the two-region boundary test (22–23 Sep), the one-paper restatement, the pre-registered predictive tests A–C and the Planck-scale, quantum-gravity and adjoint/parity tests (24 Sep), the topology review, Test M (the first pre-registered top-mass pass), the dynamics diagnosis and its pre-registered tests T1–T4 (25 Sep), the Lorentzian spectral-action jobs, the reading-A Lorentzian repair and the Reading A and restatement revisions that carry it (26 Sep), the review of Austermann's Gauss-equation dynamics (26 Sep), the frozen test of its σ₂ lead and three frozen computations on the sources of dynamics: the Majorana Hessian at the physical hierarchy, the (k_tr, n) map of Test M and Chamseddine–Mukhanov on SO(7,7) (27 Sep), and the force-field line: Kaluza–Klein on the fibre's null-direction space and four frozen follow-ups (flux stabilisation, the hybrid with finite fermions, the KK thresholds, the finite-Higgs hybrid; 27 Sep), the Majorana-triplet brainstorm and the KK repair search, and the two frozen tests they led to: Test LD (Test M with a covariant Majorana carrier) and Test FVS (the stability of the two-flux vacuum) (27–28 Sep) | [`spectral_route_2026-09/`](spectral_route_2026-09/README.md), including the paper draft `paper_reading_A/` and the notes `notes/missing_ingredients_2026-09-22/`, `notes/topology_2026-09-25/`, `notes/dynamics_diagnosis_2026-09-25/`, `notes/dynamics_tests_2026-09-25/`, `notes/lorentzian_spectral_action_2026-09-26/`, `notes/austermann_gauss_2026-09-26/`, `notes/majorana_mechanisms_2026-09-27/`, `notes/kk_repair_2026-09-27/` and `notes/ld_fvs_derivations_2026-09-27/`; the external papers in `literature/` | **active** |

## Where things stand (14 November 2026)

*29 Oct: the author has closed the search for the dynamics. The entry "The dynamics search is closed", near the end
of the block below, says why and what stays open.*

*30 Oct: the SO(10) line, explored on 29 Oct at the author's request, is closed too; its entry follows that one.*

*30 Oct: an audit of every use of the spectral action found no error that changes a conclusion, verdict or grade. Its
corrections were applied the same day; the entry "The spectral-action audit" follows the SO(10) one.*

*31 Oct: the five spectral-action corners the record had left untested were pre-registered, tested and refereed;
all five close for the constructions tested, apart from a MODEL-BUILDING class and two objects the literature
leaves undefined; none lowers the input count. The entry "The untested spectral-action corners" follows the
audit's.*

*1 Nov: the module choice is no longer a separate premise. Test MC (pre-registered, refereed) finds that the
Chamseddine–Connes bimodule is the only carrier admitting a quark Yukawa coupling, so the "additional module choice"
becomes the observed fact that quarks are massive, already implied by input (vi). The restatement, the Cartan paper
and fg carry it. The entry "The module choice" follows the untested corners.*

*1 Nov (later): carrier nondegeneracy, the other selector of the finite algebra, is not an independent premise either.
Within the almost-commutative framework (gauge fields from inner fluctuations, with unimodularity), the alternatives
gauge su(8), and the one that admits quark masses leaves two colour SU(3)'s unbroken. K1 and the observed single colour
force rule them out; quark masses alone do not. Test CN, refereed. Its entry follows "The module choice".*

*2–4 Nov: the open items of the 29 Oct closure are closed: the obstruction audit's six gaps (with Test SPS-F and gap 5),
doors H4 and H7, and Test HG-L. In the W_B sector D5 is the unique minimum of the in-sector functional (a strict local
minimum once the internal gauge fields are dynamical), but no screened principle selects the sector. None lowers the input count. Entries under "Since 2 November".*

*5–8 Nov: gauge-loop running from a shape-blind start picks D5 at every grid point (W1: a formal one-loop pass,
conditional on the premises B1–B3). The window tests that followed reach a 125 GeV Higgs only by fitting, and the
thermal neutrino fits exclude the window. No test lowers the count; everything is generic to left–right-symmetric
Pati–Salam with this content.*

*9 Nov: the author decided that strict K2 is read in its state form (SPEC §0, K2). Door H10 is CLOSED (theorem) for
the vacuum bit, so the blueprint's door table has no UNTESTED row left (the OPEN-GENERIC doors and
seam O17 remain).*

*11 Nov: the author adopted a gauged ℤ₃ in place of the declared fermion-number symmetry for the gauge-loop benchmark.
12 Nov: the author kept strict K2 against the Higgs-Parity mechanism (HP-CLOSED). 13 Nov: the two-step gauge-loop
line raises the count (TS-RAISES-COUNT; the author kept the "as in W1" reading).*

*13 Nov: the paper plan. The crux paper becomes the base of one long paper, BIG, with a short version, SHORT, and the
standalones S1–S5 (`PAPER_PLAN.md`; `PAPERS.md`). The same day four outside frameworks were re-examined (three by
literature checks, the functional RG by one targeted computation) with two further computed tests; no source for the
dynamics was found.*

*14 Nov: this file brought up to date (40 entries for 25 Oct – 15 Nov, under "Since 2 November" and at the end of
"Since 27 September"). Stale or contradictory lines found elsewhere in the record while doing so are listed in
`spectral_route_2026-09/notes/record_update_2026-11-14/STALE_LINES.txt`. The same day most were annotated (dated
"14 Nov (record update)" notes, nothing rewritten) in the files themselves, or beside them for two .tex files; files
another session was editing were left alone. The logs are `working/STALE_FIXES_NOTES.txt` and `STALE_FIXES_PAPERS.txt`.*

*13–14 Nov: the requirements audit (another session's, refereed) finds that no input drops out, but narrows the
record's reason for (ii) (it holds for texture T0 and once (iv) is in place) and corrects the description of (v),
J4, J6 and θ̄; its fixes were applied to BIG, SHORT, the
restatement and SPEC. Its best clue, Test BNL (14 Nov), closes in substance: in the declared content, at one loop,
the top doublet is never the lightest. The count does not change.*

### Since 2 November (2 Nov – 15 Nov)

Entries in date order, added on 14 Nov. Each names its folder, whether it was refereed and its commit. Where a
DISPOSITIONS file exists, it takes precedence over the note or report it disposes; read it before citing.

- **The obstruction audit's gaps, doors H4 and H7, and the heterotic levels (2–3 Nov; each frozen or refereed;
  committed 2fc7f2e).** These close the open items the 29 Oct closure listed (the audit's six gaps, doors H4 and H7,
  the heterotic gate's level residue). Their results are already in START_HERE as dated notes under "The dynamics
  search is closed" and the obstruction-audit entry; this entry gathers them. None lowers the input count.
  - **OA gap sweep** (`spectral_route_2026-09/notes/oa_gap_sweep_2026-11-02/REPORT.txt`; frozen; refereed once,
    S1–S10 applied, no verdict moved): gaps 1, 2, 3 and 6 closed. Gap 1 (W_B energetics) GAP1-COVERED, MODEL-BUILDING;
    gap 2 ((1,1,3)-only exchange on the cone) GAP2-EXTRA-INPUT-REGION: with parity kept the potential is unbounded
    along the light doublet; only on the cone without the parity partner is D5 the tuned global minimum, at the cost
    of at least three declared items; the relaxation of η GAP3-COVERED, MODEL-BUILDING; R5's second clause
    GAP6-NO-CHANGE. Applied as 32 dated notes in 8 files.
  - **Test SPS-F**, gap 4 (`…/safe_ps_full_2026-11-02/REPORT.txt`; frozen before any computation; refereed twice:
    2 / 7 / 10, then 0 / 1 / 9): gauge–Yukawa asymptotic safety with strict K2's full content, two-loop gauge and
    one-loop Yukawa. **SPS-F-DEAD with residue**: no candidate was found (no fixed point found in the registered ansatz and
    searches satisfies N_UV); 61 of 225 contents certified for every
    Yukawa tensor, 162 EXCLUDED-T, and three all-six-classes mixtures at N = 2 UNDECIDED.
  - **Gap 5** (`…/gap5_twisted_g3221_2026-11-03/REPORT.txt`; frozen with amendment A1 after a crash; refereed once,
    accept with corrections): **GAP5-DEAD** under the strict reading, at tree-level string matching (k ≥ 9, so
    g_s ≥ 1.57). It rests on condition (R), this test's extension of K2's global-form clause, and on the cap g_s ≤ 1.5.
  - **Doors H4 and H7** (`…/doors_h4_h7_scoping_2026-11-03/NOTE.md` and `SUMMARY.md`; refereed twice): H4 CLOSED
    (data), given 𝒦. H7 splits: H7a, the record's uses, CLOSED (theorem), given 𝒦 (Lemmas F and G); H7b, the
    PS-charged spin-two content it would admit, MODEL-BUILDING. H10 is the one untested door left. Applied 3 Nov as
    41 edits in 9 files (the blueprint rows H4, H7a, H7b among them).
  - **Test HG-L** (`…/heterotic_higher_levels_2026-11-03/REPORT.txt`; frozen; refereed, accept with corrections, all
    applied): **HGL-DEAD**. Where the channels that would select D5 at tree level are allowed, the couplings do not
    match at weak coupling (g_s ≥ 1.518), assuming the PS currents are present at the string scale; the free-field
    alternatives fail c ≤ 22. Record notes applied 4 Nov.
- **A state rule, and the W_B sector (3–4 Nov; refereed; committed b78f99f and 5b4dc85).** The record's pointer is
  that the missing piece is a rule for choosing a state, not a new action. These notes ask what such a rule could act
  on. All are in `spectral_route_2026-09/notes/`. None lowers the input count.
  - `state_rule_scoping_2026-11-03/NOTE.md` (referee 1 MUST / 3 SHOULD / 3 MINOR, all accepted; the referee block
    overrides the body): a non-energetic rule can only choose among local minima, and an energetic one is an action
    term. So a rule needs a framework where D5 is already a minimum. "The direction is closed" is withdrawn: no
    screened class selects the sector.
  - `o5_wb_stability_2026-11-03/NOTE.md` (estimate; referee 1 MUST / 4 SHOULD / 3 MINOR): the W_B sector is
    STABLE-PARAMETRIC only under κ/g₄² ≫ c, otherwise UNDECIDED (bounce B = 3.17×10⁵ κ²/c³).
  - `o1_s5z3_scoping_2026-11-03/NOTE.md` (referee 2 MUST / 2 SHOULD / 4 MINOR): door H22† sub-case (g) on S⁵/ℤ₃ is
    CLOSED by the content condition (the record's bulk is bosonic and induces no CS term). Its declared-term residue
    was computed the next day: `o1_leg_ii_2026-11-04/REPORT.txt` (frozen; referee dispositions appended) is
    LEGII-AGAINST in both per-factor readings (W_B's CS5 is fractional, 2/3 mod 1); the full sector-level reading is
    not computed (prior very low).
  - `wb_uniqueness_2026-11-04/REPORT.txt`, Test WBU (frozen; refereed twice, the tightening 3 MUST / 5 SHOULD /
    4 MINOR): as frozen UNIQUE-ABOVE σ* = 3. With Lemma U (for every σ > 1) D5 is the unique global minimum of Test
    S's in-sector functional at the flat W_B connection; with dynamical internal G_422 gauge fields it is a strict
    local minimum modulo gauge at quadratic order (Lemma GA), the untwisted F and S held at their declared values.
    Every G_422 bundle over L(3,1) is trivial, so the sector is a Yang–Mills basin, not a topological label.
  - `sector_principle_search_2026-11-04/` (`NOTE.md`, `P3_SCOPING.md`, `INPUT_COUNT_AUDIT.md` unrefereed; Tests P1
    and P3 frozen, refereed in `working/referee_p1_p3.txt`). **P1** ("unique vacuum, then most symmetric"): frozen
    INCONCLUSIVE (a control failed), DEAD in substance: all 16 sectors are unique, and maximal symmetry picks a sector
    with no condensate; the only rescue imposes the condensate by hand. **P3** (basin weight): frozen WINDOW; after the
    referee's MUST, CLOSED at the physical couplings (a window needs g₂/g₄ ≥ 1.54, the record has about 0.95).
    The input-count audit: declaring W_B replaces one condition by at least five declared items.
  - **Not applied:** the audit's proposed restatement wording (l.2340–2341 and l.2369: the sector is "a discrete
    flat-connection sector, metastable, not topological").
- **Gauge-loop running and an SO(7,7) reading (5–6 Nov; each workstream frozen and refereed; committed 102b47d,
  f643f1d, a16677d and 5e83592).** From a research prompt on the crux paper: can the declared inputs become
  consequences? (`spectral_route_2026-09/notes/gauge_loop_so77_2026-11-05/REPORT.md`, with `phase0/`, `w1/`–`w6/`,
  protocols and referee reports in `working/`.)
  - **W1, the Majorana vacuum from gauge-loop running: GW-PASS by the frozen rule, a formal one-loop pass with no
    robust content; P1 and P2 FAIL (K2); (i) CONDITIONAL on B1 + B2 + B3.** From a shape-blind start at Λ the loops
    make D5 the minimiser at all 1296 grid points, with no ghost and no declared sign (flat first at the 1134 points
    with a nonzero start; representation theory, Phase 0), generic to left–right-symmetric PS with this carrier. But
    the D5 quartic is already negative at m_R, so only the Gildener–Weinberg reading passes, at 5 points at the grid's
    edge, and none survives the full one-loop uncertainty. Signs (ii) and (iv) come out wrong. Referee 0 / 6 / 8.
  - **W2, SO(7,7): FAIL (K6)** for block couplings not hierarchically small (unification at 8.63×10¹⁴ GeV, cutoff at
    most about 2×10¹⁶); kinematics clean (the stabiliser's compact reduction is G_F; (−1)^{2s} = c automatic).
    Referee 1 / 3 / 8.
  - **W3, Spin(7,7) pushed further: REFORMULATION, health GHOST-BELOW-CUTOFF.** **W4, naturality: REFORMULATION** (N1
    NATURAL-CENTRAL, N2 LOCKED, N3 UNSTABLE after W5's referee; referee 2 / 6 / 7). **W6: W5-EXCLUDED** (the boost
    sector loses tree unitarity at 1.36 f, 1.7–3.2×10¹⁵ GeV; referee 3 / 4 / 8). **W5** (side session; `w5/W5_NOTE.md`,
    refereed) PARTIAL as frozen, undetermined after its referee; **W5C** (`w5/W5C_NOTE.md`, refereed): healed boosts
    screen; W5 stays excluded.
  - **R5:** none lowers the count; all are at best reformulations.
  - **Applied:** the crux paper gained the gauge-loop exception and a remark (2bb534d, refereed), from
    `PAPER_EDITS_PROPOSED.md`. *The gauge-loop line continues in the next entry.*
- **The gauge-loop line: mechanisms and the window tests (6–8 Nov; each test frozen and refereed unless marked;
  committed 3c43c76, 14a33d6, a6c2f21, 9567745 and ffc152a).** After W1 the author asked what mechanisms or observed
  physics could make the gauge-loop vacuum work more cleanly
  (`spectral_route_2026-09/notes/gl_mechanisms_2026-11-06/NOTE.md` §§0–7, one subfolder per test, protocols and
  referee reports in `working/`, main-session re-checks in `working/main_checks/`). The reframing (§0): the loops pick
  the shape; still needed are a shape-blind start (B1), a boundary scale, and signs (ii) and (iv). No test lowers the
  count of declared inputs (R5); everything is generic to left–right-symmetric PS with this content.
  - **The four follow-ups (§5).** GL-C: the strong-coupling limit removes λ_N, but Λ_b is only the one-loop pole.
    GL-S: with the (15,2,2), (ii) UNCHANGED and (iv) UNCHANGED on the grid. GL-I: CONFLICT at ξ = 1/6. GL-O: FRAGILE
    as frozen, FAIL within the model (a tuned light doublet destabilises the vacuum). GL-N: COMPATIBLE on the frozen
    range; its TENSION was a search floor (GL-NR).
  - **The window with the (15,2,2) (§6).** GL-W: Λ_b = 1.52–2.52×10¹⁵ GeV (about 30 M_WR), D5 flat first, SURVIVES
    only through a fit whose stable doublet is not its light Higgs. GL-M: COINCIDENCE-FAILS against the boost sector's
    strong-coupling scale on W1's grid. GL-Z: NO-COINCIDENCE (a compositeness start runs into the fermion lock).
    GL-H (another session): no self-consistent light Higgs. GL-HS: Higgs window EMPTY: self-consistent states exist, but
    none has a long-lived vacuum within the first-order cap on (iii). The other session's GL-W "candidate 1" (no referee read found): WINDOW-EXCLUDES.
  - **Working backwards to the Higgs (§6.5–6.7).** GL-HR: OBSTRUCTED at |E| ≤ 0.01 (refereed twice). GL-HE:
    SURVIVES-TUNED, M_h 126.2 GeV (125.10 with the dK1 correction) with D5, the band, a long-lived vacuum and (iv)
    right, by fitting (at least five boundary numbers; the count rises). GL-SQ: OUTPUT-WIDE-ACCOMMODATES (118–132 GeV
    after dK1). *11 Nov: GL-HE's point breaks the left–right parity of its boundary (Check PP; NOTE §6.6).*
  - **Fixes 1 and 2 (§7.1–7.3).** GL-T (no classical scale invariance): UNCONTROLLED (window only near the Landau
    pole, a₀ = 0.81–0.97). GL-EB ((iii) computed at the strong limit): SURVIVES-TUNED as frozen; with the referee's
    dK1 correction one record at the lower edge (122.6–123.1 GeV). Neither works cleanly. Record-level finding: the
    GL-HS matching formula omits dK1 in every GW-reading record; checked, the other session's accommodations move by
    1–2 GeV.
  - **Test GL-NR (§7.6, 8 Nov):** ADMITTED-BEST-FIT as frozen; read with the window's own scales (the moving triplet
    band, the computed triplet mass, the type-II boundary at Λ_b), the thermal neutrino fits exclude the window.
    *9 Nov: a declared non-thermal history readmits tuned type-I fits (Test GL-NT, §7.7; READMITTED-BEST-FIT,
    count-neutral).*
  - **Not applied:** the proposed edits to the vacuum-selection note (`VACUUM_NOTE_EDITS_PROPOSED.md`, E1–E6; see the
    next entry and section 5). Later tests on this line (IRU, QFP, B1T, GL-JN to GL-JN4, the two-step line) are in
    §7.8–7.15 and their own folders.
- **Where the remaining selection could come from (7–8 Nov).** With the gauge loops picking D5, what is left to
  select is a scale and premises B1–B3. Four items in `spectral_route_2026-09/notes/`; none lowers the input count.
  - `state_principle_scoping_2026-11-07/SCOPING_REPORT.txt` (unrefereed; committed ffc152a): of 21 classes of state
    rule, 18 close by the record or by orbit blindness; three survive weakly: S1 criticality (MPP), S2 spectral state
    conditions beyond first order, S3 gauge-loop self-consistency.
  - **Test MPP** (S1; `gl_mechanisms_2026-11-06/mpp/MPP_REPORT.txt`; frozen; not refereed; committed ffc152a):
    NO-SOLUTION or PLANCK-DEEPER at every combination; S1 CLOSED at one loop on this content.
  - **Test S2** (`spectral_conditions_s2_2026-11-08/REPORT.txt`; frozen; refereed 0 MUST / 4 SHOULD / 9 MINOR;
    committed 9567745): the Dąbrowski–Sitarz Hodge condition and the second-order condition on A_PS are BLIND (every
    Majorana orbit fails, D5 included, by three theorems fixed before the run). In the pre-registered reading V-EQ the
    Hodge condition passes D5 and two charge-breaking rivals, told apart only by the record's own premise D5. R5 net 0.
    S3 is left, very weak.
  - `b1_origin_scoping_2026-11-08/SCOPING_REPORT.txt` (unrefereed, main-session spot check; committed 9567745):
    nothing survives; B1 stays declared. For inner-fluctuation scalars (tr D_F²)² has exactly B1's equal-weight form
    (theorem), but the record's D_F carries other content and the spectral action has no double trace; every induced
    square from a norm-coupled sector is concave (theorem). The PS couplings meet a factor 1.41–1.52 below the window.
  - **The vacuum-selection note** (`vacuum_selection_note_2026-11-07/`, another session's research note
    `vacuum_selection.tex` with PDF and `referee_report.txt`, 3 MUST / 7 SHOULD / 5 MINOR; committed ffc152a): writes up
    W1's selection result for left–right-symmetric PS. Its referee's fixes are in; the 8 Nov updates proposed in
    `gl_mechanisms_2026-11-06/VACUUM_NOTE_EDITS_PROPOSED.md` are not, so its light-Higgs and neutrino sentences
    predate GL-HE and GL-NR.
- **What a dynamics from outside the bundle must supply: a brief (8 Nov; updated 9–10 Nov; a synthesis, unrefereed;
  committed 9567745, updated 6686575 and later).** (`spectral_route_2026-09/notes/outside_dynamics_brief_2026-11-08/BRIEF.md`.)
  Written at the author's request after Test GL-NR, on top of SPEC (K1–K4, J1–J9, R1–R6) and the 29 Oct closure.
  - What a framework must keep (K1–K4), supply (J1–J9), why the known routes failed (the three obstructions with later
    updates), what the gauge-loop line adds, what is closed, what is open, and a screening checklist (§7).
  - *9 Nov* (§8): the route-(b) target: a boson sector concave in a quantity D5 maximises, present for a job of its
    own, strong enough, in a reading where η also comes out right; aligning fields only move the bit, larger
    symmetries on the 16 are blind to it, min–max principles need ghosts, a cutoff-only κ source lands on E.
  - *10 Nov:* Tests IRU, QFP, B1T and the large-N_F scoping folded in. Nothing in it is a new result; it is the
    record's current entry test for a framework.
  - The working copy has an uncommitted 6-line edit (git status, 14 Nov), made by the requirements audit (another
    session's, refereed and applied; its own entry is below).
- **Where the Majorana order parameter could come from: the cone and strict K2 (9 Nov).** An order-parameter
  check (`spectral_route_2026-09/notes/order_parameter_check_2026-11-09/NOTE.md`, written in chat, unrefereed)
  found the proposed "gauge or geometric order parameter" sketch already closed in both its forms (Wilson line:
  U(8)-blind; vacuum alignment: wrong sign) and left the rank-one cone as the one opening. The author asked for
  both follow-ups (`notes/cone_k2_scoping_2026-11-09/`: A_REPORT, B_REPORT, SYNTHESIS.md; refereed once each,
  2 MUST / 4 SHOULD and 2 MUST / 6 SHOULD, all applied; committed 9567745).
  - **A, the cone under strict K2: ADMISSIBLE-NOT-REALISED.** A cone is admissible as a declared constraint;
    nothing confines the field to it without declaring it (κ or D5 itself: CIRCULAR). Even a free cone leaves η
    to a declared choice.
  - **B, the product form for bosons: RAISES-COUNT, net +2 to +5; NET-ZERO on (i).** With an elementary X the bit
    becomes the sign of one X quartic; under W1's premises the gauge box sets it right only for start scales below
    about 4×10¹⁶ GeV.
  - The datum moves between arenas; in none of the five built does the count fall (an inference from the cases).
  - **Applied:** the author decided (9 Nov) that a field whose discrete ℤ₂ confines is allowed under strict K2:
    the state form is the operative one (SPEC §0 and K2, K2′, dated *9 Nov*). No count moves.
- **The vacuum sign after the gauge-loop window: five scopings in one day (9 Nov).** In sequence, each at the
  author's choice (all committed ffc152a; the outside search annotated on 13 Nov, a0972bb).
  - Creative pass (`notes/creative_pass_2026-11-09/NOTE.md`; refereed once with the outside search, 1 MUST,
    applied): eight "new" principles are all in the record. A right-signed D5 preference is always boson-signed, so
    a framework needs (a) a reason to maximise over the internal state, or (b) a boson sector concave in a quantity
    D5 maximises, present for a job of its own.
  - Min–max (`notes/minmax_scoping_2026-11-09/NOTE.md`; refereed once, 1 MUST, applied): **CLOSED**; route (a) is
    gone (maximised directions are ghosts, constraints or negative-norm mediators). Sitarz's fermionic action:
    CLOSED for η, at most MODEL-BUILDING for κ.
  - Sitarz's κ term (`notes/sitarz_kappa_scoping_2026-11-09/NOTE.md`; unrefereed): **CLOSED as a source of (i)**
    on the record's arena: its own (cutoff) reading sends η to E, and with the record's normalisation it is
    10⁻¹⁴ of the quartics. MODEL-BUILDING only on the decuplet carrier with two declared items.
  - Outside search (`notes/outside_search_2026-11-09/NOTE.md`; refereed once, 5 MUST, applied): **no outside
    framework passes**; no test recommended. The GL window already starts at its norm coupling's Landau pole, so
    raising the boundary cannot readmit it at one loop (13 Nov, Check LN: REACH-UNCERTAIN beyond one loop).
  - Door H10 (`notes/h10_scoping_2026-11-09/NOTE.md`; refereed once, 0 MUST, applied): **CLOSED (theorem), for
    the vacuum bit η** (odd forms by level parity; D10 finite; 4- and 6-forms by a new blindness lemma: the image
    is su(8,8), which contains U(8)). As dynamics it is door 0. Applied to the blueprint's door table at the
    author's request.
  - No input moves. Route (b) is what is left, outside the record's content.
- **Can the quartics be other than declared? Tests IRU and QFP, and how exactly B1 must hold (Test B1T)
  (9-10 Nov).** Two frameworks written at the author's request ("be limitlessly creative", then "Next seed"), each
  with a protocol frozen before its decisive numbers, and one tolerance test. Synthesis: `notes/
  gl_mechanisms_2026-11-06/NOTE.md` §7.8-7.9.
  - Test IRU (`notes/ir_universality_2026-11-09/FRAMEWORK.md`, `working/IRU_PROTOCOL.txt`; refereed, 1 MUST;
    `working/DISPOSITIONS_IRU.txt` takes precedence): **IRU-SPLIT; kill K1 fires by one start** (D5 first in 1 of
    48). No infrared fixed ray is stable; the outcome is the start's. Exact PQ only.
  - Test QFP (`notes/quartic_qfp_2026-11-10/FRAMEWORK.md`, `working/QFP_PROTOCOL.txt`; refereed, 2 MUST;
    `working/DISPOSITIONS_QFP.txt`): **QFP-NONE**, with a computer-assisted no-zero certificate at one loop at the
    record's couplings (lost at Majorana coupling f ≈ 1.45).
  - Test B1T (`notes/b1_tolerance_2026-11-10/working/B1T_PROTOCOL.txt`; refereed, 1 MUST;
    `working/DISPOSITIONS_B1T.txt`): **B1T-NARROW.** 2.9×10⁻³ is the distance from B1 to the nearest face of the
    D5-first region, not its size; D5-first starts exist far from B1 too (GL-W). 12 Nov (RR5): with the (15,2,2),
    NARROW at λ_N = 1 on 18 directions.
  - B1 stays a premise; no input moves. Committed ac35022 and 5c8599c (last 08612a0); record lines applied to the
    GL NOTE and the outside-dynamics brief.
- **The large-N_F branch of asymptotic safety (10 Nov).** (`notes/large_nf_scoping_2026-11-10/SCOPING_REPORT.txt`;
  literature scoping, refereed once, 2 MUST, `working/DISPOSITIONS_LARGE_NF.txt` takes precedence; committed
  5c8599c.)
  - **CLOSED (literature): the fixed point is disfavoured, not refuted**; nothing controlled can be computed on it.
    Granted the fixed point, MODEL-BUILDING.
  - The referee corrected one section: Molinaro–Sannino–Wang's fixed point does make most quartics irrelevant, so
    the branch closes on existence and on the count, not on "it fixes nothing".
  - Applied: framework-design note rows (R1-R3; one earlier reading there was the wrong way round). No input moves.
- **The gauge-loop benchmark joined to the neutrinos: GL-J0/GL-J1, GL-JN to GL-JN4 and Check PP (10-11 Nov).**
  Can GL-HE's point A (D5, light Higgs, sign (iv)) also carry leptogenesis? Synthesis: `notes/
  gl_mechanisms_2026-11-06/NOTE.md` §7.10-7.13.
  - Thermal route, Test GL-J0 and its follow-up GL-J1 (`notes/gl_joint_2026-11-10/working/GJ0_PROTOCOL.txt`,
    `GJ1_PROTOCOL.txt`; frozen, unrefereed; ffc152a): **GJ0-ORDER**; GJ1 is GJ1-ORDER by the coded flag and
    GJ1-OPEN once a flag flaw is recognised, at the band's top (0.292 M_WR) only. Its points sit outside GL-NR's k
    range; nothing lowers the count.
  - Non-thermal route, GL-JN (`notes/gl_joint_nt_2026-11-10/gljn/GLJN_REPORT.txt`; refereed, 0 MUST;
    `working/DISPOSITIONS_GLJN.txt`): **GL-JN-JOINT (re-tuned 1)**, with M_h on the window's lower edge (122.29 GeV
    against 122.2) and unresolved there. GL-JN2 (`notes/gl_joint_nt2_2026-11-11/`): **GLJN2-JOINT-ROOM
    (re-tuned 1)**, M_h 124.92 GeV; "room" is against conventions and 1σ only, and the point is one family of fits
    with GL-JN.
  - Parity: Check PP (`notes/parity_partner_check_2026-11-11/REPORT.txt`; refereed with GL-JN3): **PP-BREAK.**
    Point A's boundary breaks left-right parity; with the partners added the two real completions give M_h 115.65
    (tied signs) and 135.29 GeV (opposite), both out of the window.
  - GL-JN3 (`notes/gl_joint_nt3_2026-11-11/`; refereed, 1 MUST): **GLJN3-JOINT (re-tuned 2)** on the tied-sign
    completion, with sAF fitted to M_h. GL-JN4 (`notes/gl_joint_nt4_2026-11-11/`; refereed, 1 MUST): **GLJN4-JOINT
    (re-tuned 1)**, M_h 124.75 GeV at sAF = 1; the Higgs flag holds by construction of the upstream rule, so
    nothing is gained over GL-JN3.
  - R5 not met in any: one accommodating benchmark, count up. Committed fb32969, ffc152a, 7940e9d.
- **Positivity bounds and the bootstrap (11 Nov).** (`notes/positivity_bounds_scoping_2026-11-11/NOTE.md`;
  literature look, unrefereed; committed b61de89.) Framework-design row 12.
  - **CLOSED (filter):** no bound reaches the sign of a renormalisable quartic that separates two orbits of equal
    norm.
  - By-product: gravitational positivity quotes new physics by about 10¹⁶ GeV for the Standard Model (with stated
    uncertainty). No input moves.
- **The benchmark's reheating field (11 Nov).** (`notes/reheating_field_scoping_2026-11-11/REPORT.txt`; refereed
  once, 1 MUST; `working/DISPOSITIONS_RHF.txt` takes precedence; committed ffc152a.) Can a scalar already in the
  content be GL-NT's reheating field H3?
  - **No in-model field works:** the scalon and the heavy scalars FAIL-WIDTH (by 7-11 orders), the PQ sector has
    NO SUCH FIELD. An outside singlet needs two non-zero numbers plus a declared alignment, zeros and domination.
  - R5 not met; H3 stays a declared outside field. Record note applied 11 Nov at the author's request (GL NOTE
    §7.7, one dated bullet).
- **Premise B3 and the boundary sector (11 Nov).** Two scopings, each refereed once (committed b61de89 and
  ffc152a).
  - B3 (`notes/b3_origin_scoping_2026-11-11/SCOPING_REPORT.txt`; 0 MUST; `working/DISPOSITIONS_B3.txt` takes
    precedence): **nothing survives**; B3 stays declared. It is three mass conditions, one already broken by the
    doublet tuning (v). Its cost, corrected later the same day (unit slip): the norm mass must stay below
    5-7×10⁻⁵ Λ_b² at m_R, a few parts in 10⁴ of its natural size. The record's "about 10⁻⁵" was an estimate for
    another model.
  - Boundary sector (`notes/boundary_sector_scoping_2026-11-11/REPORT.txt`; 2 MUST; `working/
    DISPOSITIONS_BS.txt`): **nothing survives** among candidate completions at Λ_b (CLOSED or MODEL-BUILDING); no
    test recommended. The unnatural part of the boundary's shape is point A's own fitted weights.
  - Applied at the author's request: dated corrections at GL NOTE l.56, after W1_PROTOCOL R7, and in the
    outside-dynamics BRIEF.md.
- **Gravity as an effective theory at the benchmark, and agravity (Test QG-S) (11 Nov).**
  - Statement (`notes/qg_eft_statement_2026-11-11/REPORT.txt`; refereed once, 2 MUST; `working/
    DISPOSITIONS_QGEFT.txt` takes precedence; b61de89): with general relativity alone the benchmark is a consistent,
    metastable quantum effective theory below Λ_b = 1.5×10¹⁵ GeV (G_N Λ_b² = 1.5×10⁻⁸); it ends at the scalar
    sector's strong coupling, not at gravity. The referee found that fermion number is a declared global symmetry
    (38 allowed quartics set to zero), which led to the ℤ₃ entry below.
  - QG-S (`notes/qg_s_scoping_2026-11-11/SCOPING_REPORT.txt`, with a DRAFT_PROTOCOL.txt; unrefereed; b61de89 ..
    4d9e5e2): no kill fires, but the expected word is fixed in advance, COEXISTS AS MODEL-BUILDING (count up by
    5-6 numbers). Recommendation: do not run the full test. Not run.
- **Fermion number gauged as ℤ₃, and parity as a gauge symmetry (11 Nov).**
  - `notes/fermion_number_fix_2026-11-11/REPORT.txt` (refereed once, 1 MUST; `working/DISPOSITIONS_FNF.txt` takes
    precedence; b61de89 .. ffc152a): **WORKS-WITH-CHANGES.** Gauging ℤ₃ ⊂ U(1)_X forbids all 38 X-charged
    quartics, is anomaly-free for three families and survives as baryon triality. It protects X mod 12, not
    fermion number; it is known in the literature; it is one discrete gauge choice in place of one declared
    global symmetry, and the PQ-charged zeros are not covered. Nothing about N_gen is derived.
  - **Adopted by the author on 11 Nov for the gauge-loop benchmark.** Applied: GL NOTE §1 row, a dated note under
    SPEC K2 (unrefereed against the rest of K2), a section in the QG-EFT report. Not applied to the crux paper.
  - `notes/parity_gauging_scoping_2026-11-11/REPORT.txt` (refereed once, 0 MUST; `working/DISPOSITIONS_PG.txt`):
    **WORKS-WITH-CHANGES.** Parity can be gauged without anomaly for any number of families (mostly already Test
    B7.1); with the ℤ₃ the group is ℤ₃ × ℤ₂, not S₃ (S₃ only for D-parity or CP). Conditional on a parity-complete
    benchmark point (Check PP). Proposal only, not adopted.
- **Strong CP at the benchmark (11 Nov).** (`notes/theta_bar_scoping_2026-11-11/SCOPING_REPORT.txt` and
  `MAIN_CHECK.txt`; unrefereed, main-session check with two corrections; committed ffc152a.)
  - **TB-TENSION (estimate grade).** θ̄ vanishes at tree level only through 13 declared CP-odd zeros (one more, the
    partners' common phase, added after Check PP); the one-loop running regenerates 1.2×10⁻⁵ to 8.2×10⁻⁵ at m_R,
    10⁵-10⁶ times the bound, unless one phase combination is tuned to about 10⁻⁵.
  - θ̄ stays a declared input; its reading changes from "O(1) at tree level".
- **Does the benchmark care about the family number? (11 Nov).** (`notes/family_number_scan_2026-11-11/
  REPORT.txt`; refereed once, 1 MUST; `working/DISPOSITIONS_FNS.txt` takes precedence; ffc152a .. 503fa39.)
  - **Not selected:** N-RETUNED at N = 2 and 4 (closed by re-tuning numbers already declared), UNDETERMINED at
    N = 1 and 5, outside perturbative control at 6-7, excluded at N ≥ 8-9 by perturbativity (generic). At C1's
    boundary only N = 3 has M_h in the window untouched.
  - R5 not met; the family number stays declared. Record lines proposed, not applied.
- **Dark matter as a job of its own (11 Nov).** (`notes/dm_job_scoping_2026-11-11/NOTE.md`; refereed by two
  independent reads, 4 + 5 MUST, all accepted; `working/DISPOSITIONS_DMJ.txt` takes precedence; committed
  9a763e6.)
  - **DMJ-NO-MERGE.** Dark matter's job fixes at most a cone of portal directions given D5, not their sizes;
    inert vacua need strong portals and a strongly coupled self-quartic.
  - The count rises: RAISES-COUNT, +3 to +5 (JP units).
- **The pole-crossing candidate (Test PX, 11 Nov; not run).** (`notes/pole_crossing_2026-11-11/working/`:
  PX_PROTOCOL_DRAFT.txt, DRAFT_NOTES.txt; two referee reads, 4 + 6 MUST; `DISPOSITIONS_PX_DRAFT.txt` takes
  precedence; committed 4d9e5e2.)
  - The draft's rule for continuing the flow through the Landau pole is not a rule, and the literature cited does
    not back it; the expected word was PX-NOT-D5. Recommendation: do not freeze.
  - **Closed at scoping, no test run** (as `crux_paper/working/currency_edits_2026-11-12.txt` l.481 records it;
    the folder itself holds no closing line). No outcome could lower the count.
- **Higgs Parity on the two-step line: scoping HP and Test HPN (12 Nov).** (`notes/higgs_parity_scoping_2026-11-12/
  NOTE.md`, with `numbers/HPN_PROTOCOL.txt` frozen; unrefereed; committed 4d9e5e2 .. 08612a0.)
  - **HP-CLOSED** by the author's decision (12 Nov) to keep K2: the 9 Nov exception is not extended to fermions
    with c = +1, which every mass-mediating fermion of the mechanism has. Had it been extended, HP-RAISES-COUNT.
  - **HPN-AGREE:** the M_t-M_h-α_s relation gives 172.55-172.79 GeV against 172.57 ± 0.29; published and generic.
  - Applied: SPEC (§0 and K2′, *12 Nov*; a note under J2) and dated, unrefereed by-products in three more record
    files (obstruction audit §2, the 25 Oct kill audit's item E6, the QG-S scoping).
- **The spin content of a metric-only theory: Lemma S (12 Nov).** (`notes/dof_lemma_2026-11-12/NOTE.md`, with
  `spin_content_check.py`; refereed once, 3 MUST, applied; committed d1bffc9 .. 7c81044.)
  - A diffeomorphism-invariant theory of the metric alone, around Minkowski space, has massive quanta of spin two
    and zero only; massless, the graviton (plus a helicity-±1 pair without an Einstein term, as in conformal
    gravity). No multiplet with an internal index, so no non-abelian gauge bosons. Textbook material, recorded for
    use. The 16 Oct chat claim "at most 2 polarisations" was wrong as stated.
  - It answers the Y¹⁴ question in its first reading. Qualified 13 Nov (S5 referee): the massless sector is not
    analysed for kernels with higher-order zeros at k² = 0.
  - Applied: crux Remark `gauge:rem:spin` and a "What stays open" clause. No grade changes.
- **Gauge loops on the two-step line (Scoping TS, 12 Nov).** (`notes/gl_two_step_scoping_2026-11-12/NOTE.md`, with
  frozen Tests TS-N1, TS-N2 in `numbers/`; refereed once, 5 MUST; `DISPOSITIONS_TS.txt` takes precedence; committed
  08612a0 .. 37217c5.)
  - **TS-RAISES-COUNT** (the author kept the "as in W1" reading of B3 on 13 Nov; under a strict reading the word
    would be TS-CLOSED). On the 20 light scalars the scale failure and the Landau pole are lost inside variant (a),
    but there is no light doublet on the grid and sign (ii) is wrong or tied.
  - Net count +3 at least. Record files annotated at the author's go-ahead.
- **The residue run-down: five never-run items (RR1-RR5, 12 Nov).** (`notes/residue_rundown_2026-11-12/NOTE.md`,
  one frozen protocol per item in `rr1/`-`rr5/`; refereed by two referees, 8 MUST; `DISPOSITIONS_RR.txt` takes
  precedence; committed 08612a0.) **None lowers the count.**
  - RR1 (Y¹⁴ trace definitions outside the indefinite-trace lemma): RR1-COVERED with one open sub-item (Li's sign
    for a fibre-dependent profile on the composite cone). RR2 (non-free orbifolds of N): RR2-NO-CHIRAL. RR3 (seed
    O14's forms): RR3-CHANGED in one label only.
  - RR4 (Test HG-1, reduced): HG1-PARTIAL; corrects one sentence of the heterotic gate note (see the 12 Nov note in the heterotic gate's entry under
    "Since 27 September"). RR5 (B1T
    with the (15,2,2)): B1T-NARROW at λ_N = 1 on 18 directions; RAY at GL-W's limit point.
  - Applied at the author's go-ahead: dated annotations in the O14 note, the indefinite-trace lemma, Test KS's
    RESULTS file, the blueprint §9.3 and the heterotic note.
- **The family number: a lower bound of three, and the H8 tight index (13 Nov).**
  (`notes/family_number_bound_2026-11-13/NOTE.md`; five referee reads in two rounds; `DISPOSITIONS_FN.txt` takes
  precedence; committed 503fa39 .. 7c81044.)
  - **NMIN-CONDITIONAL:** three is the least N at which the 38 zeros can be gauge-protected, but as a bound it needs
    a principle the record does not contain (GP-CONSISTENT-NOT-FORCED). At N = 3 the ℤ₃ of X is the only
    anomaly-free family-universal abelian symmetry.
  - **H8T-NO-TIGHT:** the tower bound ⌈5N_f/3⌉ is not attained; the true minimum is 2N_f for every N_f.
  - Also: MG-ADMISSIBLE (the CCM μ₁₂ as a home for the ℤ₃), XV-AGAINST-D5, PROP-HOLDS-WITH-CHANGES, EX-ADOPTED
    narrowly. The 11 Nov circularity is rephrased, not removed. Seven record changes proposed, none applied.
- **Four upstream frameworks: were they properly evaluated? (13 Nov, three rounds).**
  (`notes/upstream_frameworks_check_2026-11-13/NOTE.md`; refereed once per round, 4 + 3 + 3 MUST; `DISPOSITIONS.txt`
  takes precedence; committed 3694105 .. a0972bb.) No check finds a source for the dynamics.
  - Matrix models (Check M): **CLOSED under strict K2** (gauge-neutral fermions), MODEL-BUILDING without it; the
    joint-emergence row moves from "look, low prior" to CLOSED. Holography and entanglement (Check H): OPEN-GENERIC
    stands, for the family too. Discrete pre-geometry (Check D): CLOSED stands for the families read
    (OPEN-GENERIC by the obstruction audit's convention). Functional RG: not checked (a method).
  - Second round: Test M14, a (7,7) Yang–Mills matrix model, **CLOSED (computed)** by K-14b alone; Check LN, the GL
    window beyond one loop, **REACH-UNCERTAIN**.
  - Third round: Test EM, minimal entanglement in scattering: **K-E2**, the sign of η follows the channel, so it is
    not a rule; EM-D5 excluded in every reading. No record line proposed.
  - Applied 13 Nov at the author's go-ahead: 17 dated annotations in 8 record files (no deletions).
- **What an outside theory must supply, and whether all of it is required: the requirements audit (13–14 Nov).**
  The author asked what an outside theory would have to provide, whether every requirement is really required, and
  whether the record had made a mistake (`spectral_route_2026-09/notes/requirements_audit_2026-11-13/NOTE.md`; frozen `BRIEF.txt` with one new computation, Test II-3F;
  reports A–C in `working/`; refereed by two referees, 2 MUST / 15 SHOULD and 1 MUST / 3 SHOULD / 6 MINOR, all
  accepted; `DISPOSITIONS.txt` takes precedence; another session's work, not committed when entered).
  - **No input drops out.** Inputs (i), (ii) and (iv), the three the construction itself must declare, all stand, and
    so does the rest of the ledger.
  - **Mistakes in reasons and descriptions.** (ii) at three families (Test II-3F, the first three-family computation of
    the doublet spectrum): the record's sentence holds; its stated reason holds for texture T0 and once (iv) is in place, not before; before (iv) the tree level does
    not decide (ii), the light doublets, colour octets and (3,2)_{7/6} leptoquarks being degenerate within loop size.
    (v) was described wrongly: the natural scalar mass is g·M̄_Pl ≈ 1.3×10¹⁸ GeV, and the two hierarchies are tunings
    of about 10⁻⁹ and 4×10⁻³² in mass². J6 holds only for texture T0; θ̄ is a condition on declared phases, not
    Standard Model data; J4's windows need a carrier strict K2 excludes; smaller items in §0.
  - **Clues (§6), all low prior;** the best one led to Test BNL (next entry). One structural reading [I]: (ii) is the
    construction's form of the seesaw's Higgs-naturalness problem.
  - **Applied** 14 Nov at the author's instruction ("make the fixes"): BIG, SHORT, the restatement (both copies), SPEC
    (J4, J6, J8), K3 and the outside-dynamics brief (§7 says where). None of these edits re-refereed.
- **Test BNL: the box-null sector at one loop (14 Nov).** Clue 1 of the requirements audit: does the one-loop
  spectrum at D5 set input (ii), and the coloured part of (iv), at three families? (`spectral_route_2026-09/notes/box_null_loops_2026-11-14/NOTE.md`; `BRIEF.txt` frozen
  before any agent ran, hash in `FREEZE_WITNESS.txt`; two independent agents and a referee with its own engine, MUST
  none, S1–S5 accepted; `DISPOSITIONS.txt` takes precedence; another session's work, not committed when entered.)
  Strict K2 kept at the author's request.
  - **By the frozen rule BNL-UNCONTROLLED** (largest leading-log shift 0.366 s_max against the frozen line 0.3); with
    the common part set aside, BNL-REGULATOR. **In substance BNL-WRONG** (referee S4): in the declared content the top
    doublet is never the lightest colour-singlet doublet at one loop, in 18 of 18 cases, all seven schemes and three
    scales.
  - **Why:** the vector loops act as v₁(1 + 4 f₁₅) and the scalar loop is the same on every box-null state, so the top
    doublet (f₁₅ = ¼) is sandwiched between two down-type doublets (f₁₅ = 0 and 1) for every (iv) mass, apart from a
    narrow band around one crossing value.
  - **The count does not change;** clue 1 is closed for the declared content at one loop, and clue 2, "(iv) as a
    bound", is BOUND-ONLY. What an outside theory must now supply for (ii) [I, the note's §0]: a T3R-odd splitting on
    the box-null doublets that favours quark-up rows over lepton rows and exceeds the one-loop f₁₅ spread (1–3 % of
    s_max). Its record lines (§7) were applied the same day by that session, at the author's request: SPEC J3, the audit's
    note, BIG, SHORT and both copies of the restatement (not re-refereed).
- **State-setting structures: a speculative inventory with quick elimination (14 Nov; refereed).** After Test BNL the
  author asked for a highly speculative inventory of "state setting" structures that might force the missing inputs
  (`spectral_route_2026-09/notes/state_structures_2026-11-14/NOTE.md`; `BRIEF.txt`, not frozen; refereed by two referees with
  their own code, 5 MUST / 10 SHOULD, all accepted, no classification changed; `DISPOSITIONS.txt` takes precedence;
  another session's work, not committed when entered). An agent that never
  read the record proposed 50 candidates; another compiled a kill ledger from the record (211 closed ideas, 42 screen
  items with scope, 25 open items); two screeners matched the candidates against it.
  - **None of the 50 survives:** 38 CLOSED-BY-RECORD, 7 KILLED-QUICK, 4 RELOCATES, 1 REFORMULATION. The count does
    not change.
  - The frontrunner, the DeWitt-versus-majorant spurion (a 54), RELOCATES: with both Majorana blocks and exact
    left–right parity the 126's sextet stays degenerate with the decuplets, so the decuplet-over-sextet ordering is not
    obtained, and the (iv) half becomes the sign of a declared coefficient. Michel's
    rule for Spin(6,4) is the record's I2-03 (REFORMULATION); geometric parity is CLOSED-BY-RECORD.
  - Modular and KMS states: an ARGUED closure in six branches (one computed), replacing the unrefereed argument of the
    state-principle scoping's row 16. (i) needs a selection of the D5 orbit; no positive PS- or U(8)-invariant
    functional supplies it, and a point datum selects it only by breaking PS by hand.
  - Record lines applied 14 Nov by that session as dated notes: the state-principle scoping's row 16, SPEC J3 (the
    orbit requirement and the scoped Casimir anti-correlation) and the θ̄ scoping §0 (the wormhole measure RELOCATES at
    best).
- **Test L3F: the gauge-kinetic lock at three families (14 Nov).** The author asked to "test the three family lock"
  (`spectral_route_2026-09/notes/three_family_lock_2026-11-14/NOTE.md`; `BRIEF.txt` frozen before any agent ran, hash in `FREEZE_WITNESS.txt`; refereed with independent code,
  2 MUST (both record lines for BIG) / 3 SHOULD, all accepted; `DISPOSITIONS.txt` takes precedence; another session's
  work, not committed when entered).
  - **LOCK3-HOLDS** (agent and referee agree; the proof refereed as correct and complete): at three families no
    ghost-free admissible cutoff makes D5 the minimum of the spectral action. Every configuration with D5's
    heavy-neutrino masses, each spread within its family, is tail-dominated by D5, so preferring D5 needs a gauge ghost
    below 2 max M_Ni, and a minimum, even a local one, a ghost below 2 min M_Ni (a tie if the cutoff vanishes on
    [0, M_1]).
  - Scope: zero bidoublet field, flat Euclidean space, constant fields, quadratic order in the gauge background, one
    Dirac-type sector, admissible cutoffs. With the bidoublet on, the correction is about 10⁻²⁵ relative.
  - BIG's "the weak sense does not carry over" fails only against configurations that change the heavy masses, i.e.
    the family matrix F, which (i) declares; so BIG's open item "with three families, in the weak sense of preference"
    is closed as irrelevant to (i), and the requirements audit's item 17 is closed by proof. No count change.
  - Record lines (§3) applied 14 Nov by that session at the author's instruction, by hand and not re-refereed: BIG
    (Rem. `rem:lockscope`; the clause in `sup:sub:open` deleted), S3's scope remark, and a dated note at the
    requirements audit's report C item 17. `crux_paper/crux.tex` was not edited: it is frozen at d1bffc9 as BIG's
    base and still carries the old sentences.
- **Combination round: can tested structures combine to make progress on the inputs? (14 Nov; unrefereed).** The
  author asked whether several structures above the bundle might combine to give the dynamics, with the criteria
  loosened (L1 strict fall, L2 merge, L3 a testable or shared-premise trade, L4 a correlation) (`spectral_route_2026-09/notes/combination_round_2026-11-14/NOTE.md`; a
  103-row supply–cost table and a search of pairs, triples and supply chains of up to four rows in `working/`; another
  session's work, not committed when entered).
  - **No combination lowers the count,** by L1 or L2, with the ledger's premises held or relaxed. 1,665 pairs and
    26,403 triples are compatible with the premises (strict K2 alone removes 25,960 triples); of 480 live chains none
    closes on a ledger input. No new tie between two inputs (L4).
  - **One count-neutral trade (L3):** finishing the radiative su(16)/Q9 Gildener–Weinberg race
    (`spectral_route_2026-09/notes/vacuum_su16_gw_race_2026-10/`, run 1 incomplete), with the orientation from gauge
    loops, would trade (i), (ii) and the m_R tuning for the Q9 sign, a compact L-R sign and B3: net 0 or +1, untested. *15 Nov: tested (Test Q9-GW, below): the light-doublet half fails (Q9GW-FAIL-B), so the trade is closed.*
    Test BNL on the composite cone with a (1,1,3) is informative only (+2).
  - Corrections to its table (C §8) are proposed, not applied; no record lines applied.
- **Scoping EMJ: can the emergence of gravity leave behind D5's complex structure? (15 Nov).** The author proposed that
  the deeper theory is tied to the emergence of gravity, and asked for a second look at the retracted 13 Oct
  signature-transition / no-boundary line (`spectral_route_2026-09/notes/emergence_complex_structure_2026-11-15/NOTE.md`; `BRIEF.txt` frozen before any agent ran, hash in
  `FREEZE_WITNESS.txt`; two independent agents agreed; then refereed with its own code, 2 MUST / 5 SHOULD, all accepted, both
  verdicts standing; `DISPOSITIONS.txt` takes precedence; another session's work, not committed when entered).
  - **EMJ: CLOSED** (kill conditions K1–K4 all hold). **The retracted line STAYS-RETRACTED;** no withdrawn claim reopens,
    and Test G stays CONDITIONAL.
  - Why: an orthogonal complex structure exists only when both signature numbers are even, so for the geometric fibre
    D5's class exists only over a Lorentzian base, (6,4), not the Euclidean (9,1) or split (5,5) fibres (referee M2: the
    rotated tetrad slice (10,0) hosts the same family relative to u, with none fixed); every D5-class J fixes an oriented
    spatial axis and a shear, so any spacetime structure that supplies one breaks rotations (the reason for the
    separated reading); the transition supplies only the majorant, i.e. the Pati–Salam type.
  - Also (referee M1 corrects the first version's "rank 8"): a rotation-invariant Majorana composite is never rank one,
    never D5 and always colour-breaking; ranks 8, 5 and 3 all occur (observer-aligned solderings).
  - Record lines applied 15 Nov by that session, in the referee's texts: SPEC J3, the soldering-numbers scoping (below
    l.421), the early-universe scoping (J is not PS-invariant; conclusion unchanged) and the signature-transition note
    (§0, STAYS-RETRACTED).
- **Scoping DT: deeper theories above the bundle that could fix the declared inputs by consistency (15 Nov;
  unrefereed).** The author asked to continue scoping deeper theories; the bar is that a completion counts only if its
  own consistency fixes a dial, not if it carries one (`spectral_route_2026-09/notes/deeper_theories_2026-11-15/NOTE.md`; `BRIEF.txt` with the sharpened specification
  T1–T6; a record-blind generator and two screeners in `working/`; another session's work, not committed when entered).
  - **None of 40 architectures survives.** The generator killed 12 itself (the screener checked 8 of them and agrees);
    of the other 28, 17 are CLOSED-BY-RECORD, 5 KILLED-QUICK and 6 RELOCATES. The count is unchanged.
  - The pure-spinor family fails: the cone of pure-spinor squares is the record's C3, D5's Segre cone, already graded
    "the constraint itself, declared", and only supersymmetry would force it, which strict K2 forbids. Krein-signed,
    PT and fakeon versions all need a Krein-negative boost channel.
  - Seven SPEC sharpenings (§1) are proposed, unrefereed and not applied.
- **Stock-take: the search for the remaining inputs (15 Nov; unrefereed, no new computation).** After the 13–15 Nov
  rounds the author asked where the search stands; the sharpened requirements went into BIG §`sup:sub:conditions` and
  SPEC (J3, §4) the same day, by hand and not re-refereed (`spectral_route_2026-09/notes/input_search_stocktake_2026-11-15/NOTE.md`; another session's work, not committed when
  entered).
  - **The ledger is unchanged:** seven declared inputs plus θ̄. What changed is how precisely each supplier of (i), (ii)
    and (iv) is specified; most of the sharpening rests on refereed results (the lock, the sandwich lemma, the monotone
    anti-correlation, the signature condition for J).
  - About 200 structures and some 76,000 pairs and triples of tested ones were screened; none fixes an input by a
    consistency condition of its own [I, the note's].
  - Open lines named: the su(16)/Q9 race (count-neutral at best), BNL on the composite cone (informative), a θ̄ engine
    check, and door 0. *15 Nov (later), the note's dated update: the race is closed by Test Q9-GW; still open are BNL on the
    composite cone, the θ̄ check and door 0.*
- **Test Q9-GW: the su(16)/Q9 Gildener–Weinberg race completed, and the light doublet (15 Nov).** The combination round's
  one count-neutral trade, tested (`spectral_route_2026-09/notes/q9_gw_2026-11-15/NOTE.md`; refereed once, 1 MUST / 5 SHOULD / 12 MINOR, all applied;
  `DISPOSITIONS.txt` takes precedence; the race folder's first note, `spectral_route_2026-09/notes/vacuum_su16_gw_race_2026-10/NOTE.md`; another session's work, not committed when
  entered).
  - **The 22 Oct race is complete: BAND.** D5 goes flat first at ten points with κ in [1.018125, 1.056875] (run 1's κ =
    1.04 had failed on a full disk and was rerun with the unchanged code). BIG's m_R is reached at κ ≈ 1.046 under
    perturbative control.
  - **Q9GW-FAIL-B: the light-doublet half fails.** Where the up-type doublet is the lighter one (κ ≥ 1.05), tuning it
    massless makes a Φ-only vacuum 100–340 times deeper than the tuned D5 (11–14 times than the untuned one); the referee
    shows this is generic for any tree-sized positive portal in the Gildener–Weinberg reading.
  - (ii) stays declared; the combination round's trade is closed, so no count-neutral trade is left open.
- **Scoping D0P: what but supersymmetry could force a pure-spinor vacuum? (15 Nov; unrefereed).** (`spectral_route_2026-09/notes/door0_pure_spinor_2026-11-15/NOTE.md`;
  another session's work, not committed when entered.)
  - **0 of 31 candidates survive:** 24 closed by the record, 6 killed quickly, 1 relocates the dial.
  - New, unrefereed: on the 8-dimensional carrier any nilpotency route to the pure-spinor cone needs 6D (1,0)
    super-translations, which strict K2 excludes; charge-monitoring decoherence favours E and the sextet in the
    construction's readings. Its SPEC sharpenings (§1) are not applied.
- **Other work of 11-14 Nov held elsewhere (one line each).**
  - The LMS theorem scoping (`gauge_metric_paper/index_theorem_scoping_2026-11-11/`, 11-13 Nov) became paper S2
    and the note S2b; see PAPER_PLAN.md and the paper register.
  - The requirements audit and Test BNL have their own entries above.

### Since 27 September (28 Sep – 1 Nov)

The record under "The record to 27 September" below is as it stood on 27 Sep. This block adds what
came after, and nothing in it overturns that record.

- **The strategy decision (7 Oct).** The authors reviewed the whole record and closed the line of
  phenomenological completion tests. The programme turns to writing up the kinematic answer.
  - The reason: since 28 Sep every completion test took only three things from the fibre: the
    Pati–Salam group, left–right parity and g_L = g_R.
    - Every left–right-symmetric Pati–Salam model has those. So the outcomes bear on such models in
      general, not on the metric bundle.
    - Most of the tests also added declared inputs: an X-parity, a D-parity mass splitting, the
      doublet ordering, the Σ mass, κ_H, f_L and the seesaw target.
  - A new screen joins the brainstorm's six questions (below) for every proposed test: *would a
    generic left–right-symmetric Pati–Salam model with the same declared inputs give the same
    answer? If so, the test is not about the metric bundle.*
  - Tests BAU-D and M-J are frozen and their controls pass, but they were not run.
    - Each RESULTS file records the closure below its marker.
    - The frozen prefixes still verify.
    - On 8 Oct BAU-D was reopened at the user's request and run (below).
    - On 10 Nov M-J was reopened at the user's request and run on 11–12 Nov (below).
  - The restatement has been cut down to the kinematic answer, 40 → 33 pp
    (`restatement_paper/README.md`).
    - The full 40-pp draft is kept as `restatement_paper/before_2026-10-07/`.
    - A standalone paper on the lock theorem, for readers in noncommutative geometry, has been
      proposed.
    - Later on 7 Oct its Section 9 gained the Kac–Moody paragraph: the K(E10) kill test below,
      with check A26.
- **What the declared-input construction predicts: Test DIP (28 Sep).**
  (`spectral_route_2026-09/RESULTS_2026-09-28_declared_input_predictions.md`, with its design, inventory, audit and
  edit scripts in `spectral_route_2026-09/notes/declared_predictions_2026-09-28/`; committed 6f4243c; two lines of
  `design.txt` and `inventory.txt` corrected by the spectral-action audit, b96fe2c.)
  - Verdict: PREDICTIVE-NULL [reading N; A4p; NCG-SHARED] / ACCOMMODATING [reading G] /
    PREDICTIVE-NULL [reading PQ].
  - The one qualifying item is exact baryon number in reading N: no proton decay in any channel.
    - It comes from the fermion-number U(1) that the NCG action keeps.
    - The CCvS spectral PS model shares it, so it tests the NCG form, not the fibre.
  - The headline rests on a factor-10 safety rule that was fixed before freezing but after its margin
    had been seen (disclosed in its sec. 9). Under the factor-100 variant RV-100 the item is FRAGILE
    and every reading is ACCOMMODATING.
  - Peccei–Quinn is not exact for three families: the restatement's `prop:doublet` holds for one
    family only.
  - Strong CP is not solved: θ̄ = O(1) at tree level. *11 Nov: at the gauge-loop benchmark θ̄ is zero at tree level only through declared CP-odd
    zeros, and the running regenerates 1e-5 to 1e-4 (θ̄ scoping, TB-TENSION, estimate grade, unrefereed; under
    "Since 2 November").*
- **Why the dynamics keep failing: the 28 Sep brainstorm (exploratory, not pre-registered).**
  (`spectral_route_2026-09/notes/brainstorm_dynamics_2026-09-28/BRAINSTORM.md`; committed 2642e90.)
  - Three structural traps:
    - indefiniteness: the sign that makes the fibre Pati–Salam is the sign that forbids healthy
      dynamics built from it;
    - Pauli democracy: fermion-induced functionals are Schur-convex and prefer the spread vacuum;
    - one object, two jobs: every identification creates a relation, and every relation beyond group
      theory has failed.
  - Two working habits: reading approximation artefacts as dynamics, and patch-and-retest drift.
  - Its recommendation:
    - state "no dynamics from inside the construction" as a result;
    - publish the durable results;
    - go outside one framework at a time.
  - Its six-question screen (§3) applies to every new proposal.
  - The E10/E11 addendum: the level-zero Kac–Moody form is DeWitt with λ = 1/(9−n), so E11 gives
    λ = −1/2. Only n = 4 makes the observer polarisation a majorant. This is a structural rhyme, not
    a mechanism.
    - The 7 Oct kill test (below) closed the E-series line. The formula λ = 1/(9−n) turned out to be
      known (Englert–Houart–Taormina–West 2003), and the −1/2 holds for every very-extended algebra.
- **Topology and cosmology scoping (29 Sep, exploratory).**
  (`spectral_route_2026-09/notes/topology_cosmology_2026-09-29/SCOPING.md`; committed 2642e90.)
  - None of v50's topology or cosmology survives, and two of its headline numbers were errors.
  - The construction's own cosmology is small:
    - PS must break before the end of inflation;
    - baryon number is exact (reading N), so leptogenesis is the only route to the baryon asymmetry;
    - there is no inflaton, since every spectral scalar is conformally coupled, but the SM's
      metastable vacuum is safe;
    - there is no dark matter, and strong CP is open.
  - The spin–Pati–Salam global form:
    - the fermions fix (Spin(1,3) × PS)/ℤ₂ with (−1)^F = exp(3πi(B−L));
    - the NCG menu respects it, but an elementary (4̄,1,2) scalar does not;
    - ℤ₂ strings form at PS breaking.

    It is now the restatement's §5.2 (29 Sep; check A23; committed be43e4e).
- **Baryogenesis: Tests BAU, BAU-E and BAU-S (29–30 Sep).** (Committed 3980424 and 022ba45. Test BAU's protocol drafts and referee rounds are in
  `spectral_route_2026-09/notes/test_bau_2026-09-29/`; BAU-S's derivation checks and referee rounds in
  `spectral_route_2026-09/notes/test_bau_s_2026-09-30/`.)
  - Test BAU (`spectral_route_2026-09/RESULTS_2026-09-29_testBAU_baryogenesis.md`): parity's
    type-II term makes the baryon asymmetry of the texture T0 (M_νD = M_u at m_R).
    - T0-P(real): PASS in both declared histories.
    - T0-I (type I only): THEORY-LIMITED, and a certified FAIL in history H2.
    - Haar-random V_L pass in 6 of 10 cases, so the mechanism is generic to Pati–Salam.
  - Test BAU-E (`…_testBAU-E_edge_followup.md`): EDGE-ROBUST and TEMPERATURE-ROBUST.
  - Test BAU-S (`…_testBAU-S_typeII_sign.md`): the type-II coefficient taken from the
    fermion-induced tadpole under triplet parity (P_F).
    - PASS in both histories, and every strict pass has vt > 0.
    - At the best-fit angles the lowest Σm_ν is 64.1 meV, DESI-compatible by 0.1 meV. With δ and
      θ₂₃ free there is no robust floor.
    - The inverted ordering is THEORY-LIMITED.
- **Outside dynamics: a scoping and three tests (30 Sep – 1 Oct).**
  (`spectral_route_2026-09/notes/outside_dynamics_2026-09-30/SCOPING.md`, with the outcomes in §4;
  committed 156269f, 60de075, c0d5eb5 and b81dd3a. Working folders, with design briefs, protocol drafts, dry runs and
  referee rounds: `spectral_route_2026-09/notes/test_bau_l_2026-09-30/`, `…/test_msigma_2026-09-30/` and
  `…/test_s_2026-09-30/`.)
  - The scoping screened three outside principles:
    - option 1, Planck-scale criticality;
    - option 2, the vacuum as the W_B topological sector;
    - option 5, a pure-state principle.

    None lowers the input count, option 5 folds into option 2, and options 1 and 2 exclude each
    other.
  - Test BAU-L (`spectral_route_2026-09/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md`):
    leptogenesis in the doublet (cone) content PASSES under both X-parity declarations.
    - The construction fixes P² = −1 on fermions but not on the precursors X, so the sign of the
      doublet type II is a declaration.
    - The triplets are not needed. The price is a left-doublet vev of order 100 GeV.
  - Test S (`…_testS_superselected_D5.md`): MARGINAL.
    - The twisted gap of L(3,1) reaches the D5 shape tachyon (σ = 1.01–1.11) only for the lightest
      doublet-content spectra.
    - No entry reaches the margin σ ≥ 2.04.
    - Label B FAIL; P_U INCONCLUSIVE.
    - Decided under the spectral link on 13 Oct by Test S-nu (below): OVERLAP.
  - Test M-Sigma (`…_testMSigma_mpp_sigma_closure.md`): SURVIVES.
    - With the (15,2,2) Σ that the fitted n requires, the fold of the (k_tr, n) map disappears, and
      the multiple-point fit crosses the measured M_t.
    - It does so only for k_tr in 10^15.25–10^17.2 GeV, one to three decades below the Planck scale.
      At M̄_Pl it gives 174.65–176.51 GeV.
    - That is 1.4–2.3 GeV above the SM's own multiple point at fixed M_h.
- **Frozen and closed 7 Oct; BAU-D reopened and run 8 Oct.** (Committed c192f01 and 590af4f; the
  BAU-D run 6e051c9; the M-J run 2 7940e9d, its referee read 30e19a1; Check M-J-FW a3c5422.)
  - Test BAU-D (`spectral_route_2026-09/RESULTS_2026-09-30_testBAU-D_delta_floor.md`; working folder `spectral_route_2026-09/notes/test_bau_d_2026-09-30/`; frozen
    30 Sep after three referee rounds): the two-dimensional (δ, m₁) floor scan under P_F.
    - Run on 8 Oct: H2 DELTA-DEPENDENT/MAJOR; H1 UNDECIDED, because its reliability gate fired;
      not ROBUST.
    - In H2 the certified m₁ edge depends on δ.
      - For δ in 124–244° it is 3–4.25 meV, i.e. Σm_ν ≥ 62.4–64.2 meV.
      - For δ in 244–364° it is at most 1 meV, and strict passes reach Σm_ν = 60.2 meV.
    - Every strict pass has vt > 0.
  - Test M-J (`spectral_route_2026-09/RESULTS_2026-10-01_testMJ_joint_option1.md`; frozen 6 Oct
    after three referee rounds).
    - The question: does M-Sigma's fit survive the X_L light-Higgs admixture that BAU-L's
      leptogenesis needs?
    - Its first referee found that each of three free declared inputs (κ_H, f_L and the seesaw
      target) could decide the label.
    - Reopened on 10 Nov at the user's request and run on 11–12 Nov (run 2; run 1 was killed by a
      restart of the machine): **JOINT-PASS (conditional)**, refereed once after the run. The
      label stands with changes; `notes/test_mj_2026-10-01/DISPOSITIONS_MJ_RUN2.txt` takes
      precedence.
      - On the frozen 0.25-decade grid all six cells with f_L = 0 have a target (κ_H 0.128 to
        15.8) and no cell with f_L = f has one on its curve.
      - f_L = 0 is the parity-breaking reading. The referee found, post hoc and outside the
        frozen rules, that the parity image f_L = f has consistent fits at the top mass too, at
        κ_H 1 to 15.8, between grid points, in narrow windows (mapped by Check M-J-FW, below).
        "f_L = 0 only" is true of the grid, not of the model.
      - Wide windows (0.6–1 decade) exist only with f_L = 0 and κ_H ≤ 3, where the doublet
        ordering needs terms outside the declared potential and the truncated model's X_L
        direction is unbounded below. With the frozen seesaw target every window with the
        ordering inside the declared potential is narrow and lies where its solution curve begins.
      - The admixture ladder has a target at sin²θ = 0.13 and 0.18, and none at 0.25 or 0.51.
        The two failures track those rungs' larger seesaw targets, not the admixture as such.
      - Check M-J-FW (12 Nov; `notes/test_mj_fold_windows_2026-11-12/CHECK_MJ_FW.txt`; its own
        frozen rules, post hoc for M-J, refereed once; `DISPOSITIONS_MJ_FW.txt` in that folder
        takes precedence) traced the curves through their folds: **PARITY-WINDOW-KEPT**.
        - With f_L = f the cells with κ_H 3, 7.9 and 15.8 have a consistent fit at the top mass
          with the frozen seesaw target and with the protocol's C-T0 formula at the fit's own n,
          at different k_tr; the light direction is bounded and the doublet ordering sits inside
          the declared potential.
        - At a fixed target the window is narrow: 0.037, 0.006 and 0.0125 decades of k_tr. The
          longer ranges with an n-dependent target (0.13–0.155 decades) are that window moving
          with the target, not a tolerance. No BAU-L pass is known at n other than 1.
        - κ_H 0.128, 1/3 and 1 have only wide formal windows with the frozen target, on the branch
          where λ_s tends to zero from above (3e-5 to 4e-3); whether such fits count is not
          decided. κ_H is itself a declared input.
      - The count of declared inputs does not change.
- **The E-series kill test: K(E10) and the fibre chirality (7 Oct).**
  (`spectral_route_2026-09/notes/e_series_2026-10/NOTE.md`; committed 380a5d1.)
  - The question, chosen on 7 Oct as the single E-series test: does K(E10), with the (6,4)-twisted
    involution, carry a spinor whose level-zero content is the family 16 alone?
  - Verdict: CLOSED, for every representation, not only those built.
    - γ_F is i times a spin lift of −1 ∈ SO₀(6,4), and −1 acts on E10 as (−1)^level. So every
      odd-level generator anticommutes with γ_F, and no invariant subspace carries one chirality.
    - Built from the programme's own Cl(6,4), the 32 is irreducible (image so(16,16)), with J₊ as
      its only invariant real structure. The vector-spinor 320 is DKN's and contains the 16̄ too.
    - In the total space a boost-breaking dressing can preserve γ₅ ⊗ γ_F, but the trick is generic
      and the 16̄ stays at level zero.
  - The E-series line closes as a source of dynamics. The restatement's Section 9 records it as
    the Kac–Moody paragraph (check A26; QA `restatement_paper/checks/restatement_delivery_2026-10-07_ke10.py`).
  - Secondary: the observer polarisation R = τ∘T is not the restriction of E11's Cartan involution
    composed with the Englert–Houart temporal involution, which gives the time reflection T alone.
- **The minimal representation of O(6,4) and the colour-only rule (7–8 Oct, exploratory).**
  (`spectral_route_2026-09/notes/minimal_rep_2026-10/NOTE.md`; committed cacc547.)
  - The Kobayashi–Ørsted minimal representation is unitary for SO(6,4) itself, with no majorant.
    Its lowest rung is (1,2,2): the Higgs's charges.
  - Any mass rule on its ladder is quadratic in the Casimirs: m² = A + B(n+2)². A light Higgs needs
    "mass from the SU(4) Casimir only", the colour-only rule.
  - CLOSED as a source of dynamics:
    - no symmetry enforces the rule, and loops undo it;
    - its Goldstone reading needs a non-compact coset (κ_V > 1).
- **A deeper theory for the dynamics: IKKT, fourteen directions, the soldering (9 Oct, exploratory).**
  (`spectral_route_2026-09/notes/ikkt_2026-10/`, `…/fourteen_directions_2026-10/` and
  `…/soldering_2026-10/`, each a `NOTE.md` with its scripts; committed 931aaf2, cfd25f8 and 977852e.)
  - **IKKT.** The content match is CLOSED. *13 Nov: the emergent-metric look of the joint-emergence scoping was run (Check M): CLOSED
    under strict K2; a Yang–Mills matrix model in (7,7) (Test M14): CLOSED (computed). See "Four upstream
    frameworks" under "Since 2 November".*
    - Any 4D split of the ten matrices leaves an so(6)-type internal algebra (15 < 21), and four
      Weyl fermions in a 4.
    - Pati–Salam from fuzzy branes would be generic model-building.
  - **Fourteen directions.**
    - The versions with the fibre's own signs are blocked.
    - The healthy (11,3) cousin is an SO(10) GUT. Its proton-decay check is SURVIVES-WITH-EXTRAS.
      - The bundle-consistent content gives M_U = 0.9–1.35 × 10¹⁵ GeV, which is EXCLUDED.
      - Only two extra light multiplets, (15,1,1) and (20′,1,1) at m_R, reach MARGINAL
        (τ_p ≈ 5 × 10³⁴ yr).
        *30 Oct (proton-decay audit, `spectral_route_2026-09/notes/proton_decay_audit_2026-10-29/NOTE.md` §0,
        refereed): the record's rate formula of 7 Oct lacked a Fierz factor 2. Corrected, the bound on M_U rises to
        5.1–6.0 × 10¹⁵ GeV (2022 lattice input; 5.5–6.5 × 10¹⁵ with the 2017 one). With the record's matching these
        two extras then sit at 1.03 ± 0.11 times the bound, τ_p ≈ 2.7 × 10³⁴ yr against Super-K's 2.4 × 10³⁴: an
        edge case, MARGINAL with the 2022 input and EXCLUDED (0.95) with the 2017 one, and within Hyper-K's
        ten-year reach (about 7.8 × 10³⁴ yr at 90 % CL). The bundle-consistent contents sit at 0.15–0.26 of it.*
  - **The soldering as a field theory.**
    - It is healthy only through the Lorentz-scalar composite Φ = σG⁻¹σᵀ.
    - The DeWitt signature (6,4) then forces Pati–Salam × D in every vacuum found, against 4–10 %
      without it. GR's conformal mode supplies the fourth minus sign.
    - No numbers come out.
    - Check L: the two light extras have no reason.
      - The (15,1,1) cannot exist in the soldered theory.
      - The (20′,1,1) needs a 1-in-90 cancellation.
    - So the route is CLOSED as a source of derived dynamics.
- **Tests P′ and Q-Λ: two zero-parameter boundary tests (9 Oct).**
  (`spectral_route_2026-09/RESULTS_2026-10-09_testsPprime_QLambda.md`; frozen cdcaa6a4, not refereed; runs in `spectral_route_2026-09/notes/tests_pq_2026-10-09/dry/`;
  committed 6f0f405.)
  - **P′** (asymptotic safety at M_Pl in Test M's model, n = 1): INCONCLUSIVE.
    - λ_s < 0 at the central and at all 18 variants, so there is no stable declared vacuum.
    - n = 1.5 is stable but gives M_h = 122.6 GeV.
  - **Q-Λ** (the multiple-point condition at the unification point, in the leptogenesis content, with
    f₃ from the BAU-S passes): INCONSISTENT.
    - M_t = 171.3 and M_h = 125.7 GeV at f₃ = 0.75, but λ_s = −0.11 there.
    - Where λ_s > 0, M_t ≤ 163.5 GeV.
  - Both die on λ_s: one coupling, f, has two jobs (Trap 3). The Q-Λ near miss is a signal, not a
    result.
- **λ characterised by the diffeomorphism symmetry (10 Oct; refereed).**
  (`spectral_route_2026-09/notes/lambda_from_geometry_2026-10-10/NOTE.md`; committed 10 Oct with the restatement
  revision and the standalone paper.)
  - Diffeomorphisms act on the bundle of metrics. Their symbol at a covector k is the gauge plane
    N_k = {k⊙ξ}, the pure-gauge modes of a wave.
  - Among all bilinear forms on Sym²T*, assumed neither symmetric nor invariant, those that vanish on N_k for every
    k in an open set of null covectors (any indefinite signature) are exactly the multiples of G_{−1/2}. The proof
    is elementary, and the uniqueness is checked exactly.
  - A product ghost symbol Φ(k)M forces the DeWitt form of M, so no base metric is needed.
  - Null gauge planes force the conformal sign (n negative directions are needed, the shifts supply n − 1).
  - With it come:
    - harmonic gauge as N_k^⊥;
    - the graviton polarisations as the positive quotient N_k^⊥/N_k;
    - the signature (6,4) = (2 + 4, 4), and so the Pati–Salam compact type.
  - F2 ("N_v totally null only at λ = −1/2", 16 Sep) was the computational core. The new content is the gauge
    reading and uniqueness without invariance. The de Donder identification, the (2,0) quotient (F2) and the
    signature at −1/2 (F1-SIG) were already on record.
  - Referee verdict: −1/2 is characterised, not derived.
    - The premise, that the fibre metric is the graviton's field-space metric with null gauge modes (the
      minimal-gauge, or Vilkovisky, choice), is a physical input that the bundle does not contain.
    - Under Gate 588 it is a one-for-one exchange, AX-LAMBDA ⇝ AX-GAUGE-ISO, not a reduction of the inputs.
    - Within the DeWitt family part (b) is known (Giacchini–de Paula Netto–Shapiro 2020; Vilkovisky 1984).
    - For the photon, Lorentz invariance alone already fixes the field-space metric.
  - The restatement carries it in Section 2, with the volume element as a second characterisation (checks
    A27–A28; 33 → 39 pp after the second revision); Main Theorem A keeps λ < −1/4. A standalone paper is
    `gauge_metric_paper/gauge_metric.tex`.
    - 11 pp; no author line in this version.
    - Second version: recast around the gravity side after an outside review; Pati–Salam is a scoped remark.
    - Ancillary checks 64/64.
- **Dark energy, dark matter and singularities: a brainstorm (10 Oct, exploratory, refereed).**
  (`spectral_route_2026-09/notes/cosmology_2026-10-10/BRAINSTORM.md`; committed ac99733.)
  - No cosmological ingredient supplies the vacuum dynamics.
  - The cosmological term's second variation is G_{−1/2}.
  - The spin–PS global form excludes N = 1 supersymmetry, and with it R-odd dark matter.
  - The 29 Sep inflaton check used the non-conformal sign of ξ. With the conformal sign no spectral scalar inflates.
- **The quest for numbers: four routes scoped (10 Oct, at the user's request).** After the gauge
  characterisation, four routes to dynamical or numerical predictions were scoped. Three are closed by the record:
  - flavour (`spectral_route_2026-09/notes/flavour_scoping_2026-10-10/NOTE.md`): "no 120" is a one-family rule,
    so the Dirac Yukawas are free at three families;
  - quantum-gravity boundary conditions (`…/notes/qg_boundary_scoping_2026-10-10/NOTE.md`): the 30 Sep–9 Oct
    tests cover it, and a radiative reading puts Pati–Salam breaking near 10¹⁹ GeV, 1.9 × 10⁵ above m_R;
  - the minimal representation (`…/notes/minimal_rep_2026-10/NOTE.md`, addendum §7).

  The fourth, a declared principle (`…/notes/declared_yukawa_scoping_2026-10-10/NOTE.md`), led to Test Y.
- **Test Y: a declared Spin(10)-factorised Yukawa tensor at the programme's scales (11 Oct; refereed before the
  freeze).** (`spectral_route_2026-09/RESULTS_2026-10-11_testY_declared_yukawa.md`; frozen 6201d92d; scripts
  `scripts/ty_*.py`, records `results/ty_*`.)
  - The principle P-Y: one family matrix per Spin(10) label of the three-family menu (Y₁₀ and Y₁₂₆ symmetric,
    Y₁₂₀ antisymmetric). It is fitted to 18 flavour observables at m_R, with the Majorana VEV w and the BAU-S
    type-II band.
  - **Verdict: PASS-BROAD (NO-ONLY).** The full menu (V2) fits all 18 observables exactly, in both orderings and
    in all 17 variant jobs. Those include scale-free fits, both octants, tight floors, type I only, real VEVs of
    either type-II sign, other matching scales and one-loop running.
    - It predicts nothing. δ_PMNS is free. m_lightest runs from below 10⁻⁴ eV to at least 0.24 eV (cosmology
      cuts it to 0.023 eV), and m_ββ reaches about 0.1 eV.
    - NO-ONLY comes from NuFIT's own Δχ²(IO − NO) = 6.1, not from the model.
    - The programme's scales do not bite: v₁₂₆ floats in a window about two decades wide.
  - The minimal form (V1, no 120) is POOR in both orderings, on θ₂₃ in NO as in the literature. Its seed sets
    disagree, so it reads SEARCH-UNSTABLE.
  - A post-run diagnostic found that the m_lightest profile's upper edge was an exploration artefact. It does not
    affect the verdict.
  - The test bears on the declared principle, not the bundle (7 Oct screen). The declared-principle route gives no
    numbers.
- **An outer theory for the dynamics, and the global form as a UV filter (11 Oct, at the user's request).**
  - **The decision.** The dynamics must come from a theory outside the bundle, with the bundle as the kinematic
    layer. The requirements were worked out in chat: K1–K4 kept, J1–J9 to supply, R1–R5 rules. The screen note's §0
    records only K2, K2′ and J2; the full spec is in `spectral_route_2026-09/notes/dynamics_blueprint_2026-10/SPEC.md`
    (14 Oct).
  - **The screen.** It asks which UV frameworks carry the spin–PS global form. Two versions are tested:
    - K2: (−1)^{2s}c = +1 on every state, with c = exp(3πi(B−L));
    - K2′: (−1)^F = c·h, with h in an extra gauge factor.

    (`spectral_route_2026-09/notes/k2_uv_screen_2026-10-11/NOTE.md`; scripts `k2_group_theory.py` and
    `k2_heterotic_10d.py`; literature reports `LIT_A/B/C_*.txt`.)
  - **EXCLUDED.**
    - Every N = 1 supersymmetric completion and every type II/I brane construction, supersymmetric or not. They have
      a gauge-neutral gravitino, and their NS bosons share Chan–Paton bifundamentals with their R fermions.
    - Brane supersymmetry breaking.
  - **CARRIES-H (K2′).**
    - The non-supersymmetric heterotic strings. In 10D, (−1)^F is a central gauge element on every state of
      SO(16)×SO(16), SO(16)×E8 and the tachyonic SO(32). The relation survives smooth compactification, and it
      holds for every phase choice in Faraggi–Matyas–Percival's S̃ class of Pati–Salam models.
    - Tachyon-free type 0′ orientifolds, with h in the U(1)s.
  - **Group theory.** Under K2 every elementary PS → SM Higgs is the (10,1,3) or larger. The triplet content is
    therefore forced, not chosen. In heterotic strings that Higgs is massless only at Kac–Moody level ≥ 4, and no
    such model has been built. No single open string carries it.
  - **J2 is unavailable in every known K2-carrying string class.** J2 is a 4D PS phase down to m_R with an admissible
    breaking:
    - heterotic S̃ models break PS at the string scale;
    - S-models break it with forbidden would-be sfermions;
    - type 0′ needs an h = −1 (4̄,1,2).
  - No source read states the (−1)^F link; its novelty is unchecked.
  - Checked 14–15 Oct (below): the forced triplet content is Martin's 1992 criterion for gauged R-parity, now cited, and
    K2′ adds only Martin's gauged matter parity. What is the programme's own is the origin of the gluing and the
    all-states version, strict K2 (screen note, addendum of 15 Oct).
- **The type 0′ Pati–Salam brane kill test (12 Oct, pre-registered, run).**
  (`spectral_route_2026-09/notes/type0prime_ps_2026-10/NOTE.md`; scripts `t0p_*.py`, with logs and run JSONs
  beside it.)
  - **Set-up.** Type 0′ (Ω′R) on T⁶ with intersecting D6-branes, using the rules of Blumenhagen–Körs–Lüst
    (hep-th/0202024). The code reproduces their model: tadpoles, chiral spectrum and all six Table 4 ground-state
    energies. The search covers |n|, |m̄| ≤ 3 on four lattice classes: 1.75 × 10⁶ visible triples.
  - **Verdict: PASS-CANDIDATE** (pre-registered).
    - Run 1's candidates were all brane–antibrane constructions.
    - A post-hoc variant that forbids brane–antibrane pairs still passes.
  - **The best candidate, #460 (rectangular tori):**
    - three families, and nothing else charged under SU(4);
    - a hidden mirror U(4)′, whose exotics are vector-like under the SM;
    - tachyon-free at u* = (2, 2, 2.1), with open-string E₀ ≥ 0.074;
    - the h = −1 (4̄,1,2) can be made massless;
    - g₄ = g_L can be reached at the string scale.
  - **A new closed-string condition** (derived in the note; not in the literature read). Kaluza–Klein and winding
    modes of the 0A tachyon survive Ω′R unless u ≥ 2 (rectangular torus) or u ∉ (0.134, 1.866) (tilted torus).
    BKL's own stabilised point fails it on two tori.
  - **Not established:** a vacuum (the dilaton tadpole is uncancelled and the moduli are unstabilised), the U(1)
    masses, strict K2 (only K2′), any numbers.
- **λ = −½: how fixed it can be made, and the so(4) factor (12 Oct, at the user's request).**
  - **Test DH** (`spectral_route_2026-09/RESULTS_2026-10-12_testDH_dirac_hkt_lambda.md`, frozen 341e8f68, EXIT F; runs and referee in `spectral_route_2026-09/notes/test_dh_2026-10-12/`;
    committed fb647c2).
    - The fibre co-metric restricted to the primary constraints π^{0μ} = 0 has parameter λ/(1+λ) in every
      dimension and for every observer.
    - So the ADM/HKT supermetric is reached only at −½.
    - Referee: this relocates the choice into the premise; it does not remove it.
  - **Test VH** (`..._testVH_volume_hessian.md`, frozen 54bcb0a3, EXIT V (runs and referee in `spectral_route_2026-09/notes/test_vh_2026-10-12/`)).
    - The volume-Hessian route is gauge-free but off-shell and depends on the field variables: g gives −½, g⁻¹ (the
      Dirac symbol) +½, frames −1.
  - **Gauge-metric paper, third version** (row GM; committed d2f1daf, remark added 12 Oct).
    - It is resequenced as one principle (null gauge modes have zero length) and its chain: the value, the harmonic
      gauge and the Fierz–Pauli closure, the conformal sign, the canonical supermetric, the cosmological term, and an
      inventory showing that each other route adds a dynamics and one choice.
    - Knopki–Kuntz's measure flow (arXiv:2511.15466) is the same premise, not an independent derivation.
  - **The so(4) factor** (`spectral_route_2026-09/notes/so4_soldering_2026-10-12/REPORT.md`, 31/31 exact): CLOSED.
    - The null soldering S_k = P_−(k⊙ξ): T* → V_− is an isomorphism but not an so(4)-connection.
    - No real homomorphism so(1,3) → so(4) exists.
    - Averaging over null directions gives the observer's so(3) connection plus ∇u.
    - Theorem 4.1 does not cover so(4) separately, and Gate 538 is suspended; the closure does not use either.
    - The result is the paper's Remark 9.1.
  - **Later on 12 Oct: the gauge principle carried into the restatement and the measure.**
    - Restatement (row RS, 40 pp): the gauge condition is now the premise of the selection. It forces the sign
      λ < −1/4, which was previously taken from GR.
      - rem:lambda gains the chain; rem:volume is limited to the variables g_μν and to off-shell use.
      - New: rem:so4 and checks A29–A30.
      - Applied by `restatement_paper/checks/gauge_principle_2026-10-12_apply.py`; QA by
        `restatement_delivery_2026-10-12_principle.py`.
    - Gauge-metric paper (20 pp), Prop 7.6 / Rem 7.7: at one loop in the minimal gauge, λ enters the measure only
      through the conformal direction.
      - With Knopki–Kuntz's cutoff the weight is log((1−n/2)/(1+nλ)); the weight is scheme-dependent.
      - At −½, in any scheme, the measure reduces to its normalisation.
      - 87/87 checks. Refereed together with the restatement revision
        (`restatement_paper/checks/referee/REPORT_principle_2026-10-12.txt`).
  - **What a Lorentzian metric can generate** (`spectral_route_2026-09/notes/lorentzian_naturality_2026-10-12/`).
    - Compact gauge connections built from the metric are trivial on the maximally symmetric vacua, flat on FRW and,
      if regular, without linear field strength around Minkowski.
    - So the Pati–Salam connection is independent data, given its propagating bosons.
    - This replaces the suspended Gate 538 (trust rules below).
  - **Could the time direction supply the gauge fields or the vacuum?** (scoping note
    `spectral_route_2026-09/notes/time_direction_scoping_2026-10-12/NOTE.md`; Test TT,
    `spectral_route_2026-09/RESULTS_2026-10-12_testTT_time_reversal_twist.md`, frozen ca77fdb4, refereed, run 1 EXIT N (runs and referee in `spectral_route_2026-09/notes/test_tt_2026-10-12/`)).
    - One map does both jobs. The observer's time reflection defines the compact Pati–Salam algebra, and it sends the
      boosts into the non-compact (6,4) block. So the time direction explains why the gauge fields and the vacuum come
      from outside the metric; it supplies neither.
    - A physical time direction (aether) is allowed only with c₃ = −c₁ tuned and c₂ declared. In an isotropic universe
      it supplies only the Pati–Salam type: no J, no D5, no scales. Two literature routes not in the record (Goldstone
      gauge bosons of a timelike condensate; the CPT-symmetric universe) are a reformulation and a choice of quantum
      state.
    - Test TT: the antiunitary geometric time reversal is charge-conjugating, and P·T equals the CPT operator exactly,
      so imposing it is imposing the left–right parity. The Standard Model's charge-preserving T is not geometric.
      D5, strong CP and the left–right bit are unchanged; the arrow of time can bias only P-even, T-odd charges.
    - The restatement's Remark rem:observers now states that escape clause precisely, with Section 9 to match
      (`restatement_paper/checks/observers_2026-10-12_apply.py`, QA 12/12, 40 pp).
- **The last undecided vacuum mechanism: Test S under the spectral link (13 Oct, pre-registered, refereed, run).**
  (`spectral_route_2026-09/notes/test_s_nu_2026-10-13/`: scoping, build report, referee report and dispositions;
  Test S-nu, `spectral_route_2026-09/RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md`, frozen e49ee447, run 1;
  committed 133e017.)
  - Test S was MARGINAL because its near-threshold spectra had their leptogenesis computed at M_WR = m_R, a W_R mass
    the spectral link does not give them. Test S-nu reruns Test BAU-L's cone cards on a grid of W_R masses
    (m_R × 1.25^−k, k = 0–7) and follows every strict pass to the W_R mass where its leptogenesis W_R mass equals its
    link mass √(ΣM²/8).
  - **OVERLAP; P_U SUPERSELECTED.** 116 L1-consistent strict entries. 17 grid-cell entries and 25 exact fixed points
    have σ ≥ σ_hi (up to 87 and 53), all at M_WR = 1.0e13–2.4e13 GeV, carried by L-II's untuned sub-scan (X-parity P).
    The grid-cell carriers have their producing state at the tail boundary (z = 3); the exact fixed points mostly inside
    it (z = 2.06–2.98; corrected 14 Oct, the results' Observation 2 had said all at z = 3). Stage R0 reproduced Test
    BAU-L exactly; the result holds in every precision variant and with Test BAU's literal reheating temperature.
  - So D5 is kinematically stabilisable in the W_B sector for these spectra: a metastable choice of sector, not
    dynamics, and the input count does not fall. Under X-parity P∘Z₂ᴸ the OVERLAP rests on one grid-cell entry whose
    exact fixed point is not a strict pass (fragile); under P it is robust.
  - The restatement records it (14 Oct): the W_B sector is a declared alternative in Remark rem:principles and the
    Conclusion, no longer undecided (`restatement_paper/checks/wb_sector_2026-10-14_apply.py`, 40 pp).
  - **The tail edge: Test S-nu-T (14–15 Oct, pre-registered, refereed, run; EDGE-ROBUST).**
    (`spectral_route_2026-09/RESULTS_2026-10-14_testS-nu-T_tail_rule.md`, frozen 077846e2, run 1; notes in
    `spectral_route_2026-09/notes/test_s_nu_tail_2026-10-14/`.) Because the tail threshold enters only through the tail
    set, the record already kept the OVERLAP at thresholds 2.9 and 3/1.4. Test S-nu-T lowered the threshold to Test
    BAU-E's 2 (decisive) and 1 (recorded), re-searched grid points 2–7 and followed every pass to its fixed point.
    - At z_tail = 2: 12 grid-cell entries and 8 exact fixed points clear σ_hi (σ up to 35 and 25; fixed points at
      1.26e13–2.32e13 GeV), 6 of them with interior producers. At z_tail = 1: four fixed points (σ 4.7–15.1) whose
      producers are relativistic at the start (z_start ≤ 0.71). The first stage reproduced Test S-nu exactly (1298
      points); the carriers are TEMPERATURE-ROBUST.
    - So the tail-edge caveat is retired: the OVERLAP is "edge-robust at z_tail = 2 and 1". P_U SUPERSELECTED is cited
      under X-parity P; under P∘Z₂ᴸ the stricter rule leaves only MARGINAL fixed points. Test S-nu's own carriers do
      not survive the stricter rule; new passes and fixed points carry it.
- **Where the Pati–Salam bundle could come from: a survey (14 Oct, exploratory).**
  (`spectral_route_2026-09/notes/gauge_bundle_mechanisms_2026-10-14/NOTE.md`, three read-only surveys and a synthesis;
  committed 2f035ec.)
  - It covers what the 13 Oct survey of 28 routes did not: frameworks that carry a gauge bundle intrinsically with an
    action other than the spectral action, principles that hold an external bundle, and UV completions under K2′.
    Nothing found selects or forces a lever specific to the bundle (the PS type, LR parity, λ = −½, the (6,4)
    signature, the spin–PS gluing, one 16 per family).
  - Intrinsic frameworks: generalised geometry closes (the 24-dimensional majorant coset SO(6,4)/(SO(6)×SO(4)) is the
    scalar manifold of 4D N = 4 supergravity with four vector multiplets, where Pati–Salam is composite); causal
    fermion systems are UNCLEAR with a low prior (closed on 16 Oct, below); the rest were already closed.
  - Holding principles: quantum-gravity and emergence arguments ask only for some gauged element equal to (−1)^F;
    among abelian extensions a(B−L) + bY works iff a ≠ 0. G_F contains a Spin-ℤ₄ structure (z = (i·1₄, 1, −1)).
  - UV completions: the 13 Oct K2′ algebra is correct, but in supersymmetry K2′ is Martin's gauged matter parity, which
    generic supersymmetric GUTs satisfy; strict K2 is the only version with bundle-specific content (adopted
    in the blueprint's `SPEC.md`; on 16 Oct the author decided to keep it). Super-no-scale
    heterotic PS (a GF(2) certificate on FRVG's Model 2), type 0′ as a numbers layer (no 4D Minkowski or de Sitter
    dilaton stabilisation is known), G₂/F-theory and warped SO(11) gauge–Higgs are closed.
  - **Prior art.** The forced triplet content (the K2 screen's G2) is Martin's criterion for gauged R-parity
    (hep-ph/9207218, read in full). The restatement cites it from 15 Oct, one sentence after prop:spinps-fields
    (`restatement_paper/checks/martin_citation_2026-10-15_apply.py`, QA `restatement_delivery_2026-10-15_martin.py`,
    40 pp), and the screen note has a 15 Oct addendum.
  - The double copy (`spectral_route_2026-09/notes/double_copy_scoping_2026-10/NOTE.md`): CLOSED as the reason a
    separate bundle has the fibre's shape. Colour–kinematics duality is agnostic to the colour group; the fat
    graviton's form is DeWitt at λ = 0, (7,3); the (6,4) form is the dilaton-free graviton's.
- **A no-go blueprint for the dynamics (14 Oct, refereed).**
  (`spectral_route_2026-09/notes/dynamics_blueprint_2026-10/NOTE.md` and `SPEC.md`; committed 2f035ec.)
  - One no-go for dynamics built on the kinematic layer, with all 27 hypotheses listed; each part is labelled THEOREM,
    LEMMA, COMPUTED or PATTERN as the record supports it. Every hypothesis is a door. The 30-row door table had 14
    closed, 7 open only as declared input, 2 open but generic and 7 untested (H22† has since moved to declared input,
    below).
  - The pattern: what bears on the dynamics beyond the kinematics is global, discrete, signature-specific or set at a
    boundary. No local, continuous, Lorentzian mechanism tested has derived a number or the vacuum datum.
  - A new framework must name the hypothesis it drops for each target, carry strict K2, and supply at least one of:
    - a reason for the sign that selects the vacuum orbit, from a bosonic term the fermions do not induce;
    - a non-energetic selection of a global sector (H22†);
    - a redundancy that removes matter's V₋ ghosts while keeping the Higgs mechanism (H9). Closed by a theorem on
      15 Oct (`spectral_route_2026-09/notes/door_h9_redundancy_2026-10-15/NOTE.md`, refereed): the norm sign of a
      finite so(6,4) multiplet is a central gauge element (q = 4 is even), so no pure-gauge state lies inside a scalar
      multiplet and GR's mechanism cannot be copied for matter. The electroweak bidoublet and the PS-breaking (10,1,3)
      sit on opposite sides of the fibre's sign, so both are healthy only for declared, opposite multiplet signs (KG's
      dichotomy, now derived).
  - `SPEC.md` records the outer-theory spec K1–K4 / J1–J9 / R1–R5, until then only in chat. It adopts strict K2:
    on 15 Oct the author left the choice between K2 and K2′ open, and on 16 Oct decided to keep strict K2.
  - Its §8 (15 Oct) consolidates everything that followed: the double copy, door H22† with (g) and NG-V5†, DIP-2 and
    the Martin citation, and lists what is still open.
- **No principle selects the W_B sector, and energetics finds no window (14–15 Oct, refereed).**
  (`spectral_route_2026-09/notes/door_h22_sector_selection_2026-10/`, `.../door_h22_g_cs_parity_2026-10-15/` and
  `.../ng_v5_sector_energetics_2026-10-15/`; committed 99aed58.)
  - Door H22†: seven classes of non-energetic sector selection were screened: no-boundary and tunnelling weights,
    Coleman α-parameters, initial conditions and history, counting and entropy, consistency filters, anthropic and
    uniqueness arguments, and (g) a Chern–Simons integrality filter with a Haar quench. None selects W_B without
    presupposing the Standard Model or declaring the sector. The blueprint's H22† row moves to declared input.
  - The interpolation identity: for every bulk field, W_B twists exactly ¾ as many components as the sector
    D = (ω, ω, ω̄, ω̄), so every one-loop sector functional takes the value ¼F(trivial) + ¾F(D) at W_B, and no monotone
    weight picks it. A random initial holonomy (the maximum-entropy candidate) ranks W_B 12th of 16.
  - Sub-case (g) is CLOSED for L(3,1): exact parity forbids no sector, the induced θ is not the factor's CS(ρ), and the
    bulk content cannot induce the term.
  - Energetics (NG-V5†, tree level plus one loop over the 16 sectors on L(3,1)): NO WINDOW, in 0 of 2016 cases at Test
    S-nu's carriers and none at Test S-nu-T's. The cone potential's depth ratio is exactly 4, so the tree level obeys
    the same identity; no content of either statistics gives W_B a strict window.
  - So the W_B sector holds D5 robustly (Test S-nu-T) but only as a declared initial condition.
- **The declared inputs tested together under strict K2: DIP-2 (15 Oct, refereed; no test frozen).**
  (`spectral_route_2026-09/notes/joint_package_k2_2026-10-15/NOTE.md`; committed a1b2823.)
  - Two packages pass every condition at once, both already on record: B, the four-dimensional triplet content (DIP's
    card C0; M_WR = m_R = 4.52e13 GeV), and A1, the W_B cone with the precursor pair identified modulo c (Test
    S-nu-T's carriers; M_WR = 1.18–2.32e13 GeV under X-parity P). A2-S is consistent only classically; A2-X has no
    type II.
  - Beyond a generic LR-PS model the only output is DIP's null, NCG-shared item (no proton decay in reading N), and it
    is fragile under the factor-100 rule. The neutrino bands and scales are generic or set by declared inputs.
    Bundle-specific outputs: none. Declared items: B 23, A1 34.
- **The gauge-metric paper, fourth version (15 Oct, refereed; committed c55f8f8).** (`gauge_metric_paper/gauge_metric.tex`,
  row GM: 30 pp, ancillary checks 134/134, referee report `REFEREE_2026-10-15_v4.txt`; the third version is in
  `before_2026-10-15/`.) It is built from the extension study `gauge_metric_paper/extension_2026-10-15/REPORT.md`
  (directions A–F, 148/148 checks, exploratory), following its recommendations.
  - **Reverse closure (Thm 4.4).** Gauge invariance and minimality in the (P) gauge force the Fierz–Pauli symbol, the
    Feynman weight and G_{−1/2}, with no Lorentz covariance of the symbol assumed. Among the nondegenerate G_λ only
    −½ closes in its own orthogonal gauge (de Donder with β = −λ) with a local weight (Prop 4.6); with k-dependent
    weights every λ ≠ −1 closes, non-locally.
  - **Complex null covectors (Prop 3.6, Rem 3.7).** Read over complex null covectors, (P) gives G_{−1/2} for any
    nondegenerate complex metric, so also in Euclidean signature. It fixes the fibre metric and the conformal sign,
    not a contour.
  - **The Euclidean window (Thm 6.3, Cor 6.4, Rem 6.5).** The Schur complement of G_λ over a gauge plane is both the
    canonical supermetric (timelike k) and the slice metric of the Liu–Marolf–Santos (LMS) contour rule (Euclidean
    k). Its pencil with the Fierz–Pauli symbol has ratio ρ = (2−n)(1+λ)/(1+nλ) on the gauge-invariant conformal mode.
    So agreement with thermodynamics requires ρ > 0, the window −1 < λ < −1/n, at the level of the symbol, and ρ = 1
    only at −½. The converse rests on LMS's numerics, for Λ ≤ 0. For Λ > 0 the conformal-Killing gauge modes on Sⁿ
    have negative norm throughout the window.
  - **Section 10.** No gauge-independent on-shell quantity depends on the value of λ, for a fixed contour
    prescription. Its sign enters through contour and phase prescriptions, and the off-shell selections of −½ are
    forms of the closure.
- **The λ line after the fourth version: de Sitter, matter and the signature path (15–16 Oct, exploratory;
  committed c55f8f8).** Each folder has a `NOTE.md` and its checks; unrefereed unless marked.
  - `gauge_metric_paper/lms_positive_lambda_2026-10-15/` (43/43). On Sⁿ the LMS rule converges only with the volume
    mode on its real contour and the conformal Killing vectors as gauge: for α = 2λ in (−(n+3)/(n+1), −2/n), with
    Polchinski's phase i^(n+2) at every α. In de Sitter cavities it reproduces the black-hole transition and fails on
    the cosmological side (the second transition and the caps) for every α.
  - `…/lms_microcanonical_caps_2026-10-15/` (18/18), `…/lms_microcanonical_constraint_2026-10-15/` (27/27) and
    `…/lms_microcanonical_representative_2026-10-15/` (18/18). The final verdict is the last note's **Laplace-last**,
    the inverse Laplace transform of LMS's canonical Z(β): every black hole has index 0 at every α in the window, and
    every de Sitter cap −1 against 0 from thermodynamics, so the canonical cap mismatch survives. The first two
    notes' "ensemble effect" and α = −1 statements hold only when the period is integrated before LMS's rotation
    (T-first). LMS's rule is established only at fixed period (their paper read in full on 16 Oct).
  - `…/matter_window_2026-10-15/` (73/73). The window wave by wave with matter, as a Schur-complement criterion.
    Einstein–Maxwell: the window is LMS's premise. Einstein–scalar: the premise is necessary but not sufficient, so
    LMS's matter conjecture (their §5) is false as stated for scalars. The programme's scalars shift nothing
    (K₀ − 1 ≤ 3 × 10⁻⁶).
  - `…/matter_window_ir_2026-10-15/` (26/26). Schwarzschild–AdS₄ cavities with a constant scalar: the UV window is
    confirmed and the thermodynamic mode is universal. Inside the window the rule over-counts only by pairs, and a new
    infrared condition, K_IR ≤ 0, restores agreement on every saddle sampled.
  - `…/matter_window_hairy_2026-10-15/` (28/28). Hairy AdS saddles: no local analogue of K_IR decides agreement. The
    gauge block can turn indefinite inside the window, and a trace–scalar mixing threshold falls as the hair grows.
    Einstein block-diagonal metrics with C > 0 agree, with one corner exception.
  - `…/einstein_block_diagonal_2026-10-15/` (25/25). Those metrics fail exactly in a lens at the corner (λ → −¼,
    C → 0), iff θ₁ < 0 (the "only if" numerically). Theorem: A_pp > 0 excludes failure near the corner.
    Thermodynamically stable saddles fail too.
  - `…/mixing_threshold_2026-10-16/` (16/16). The pure-trace (t, p) pencil does not predict the mixing threshold. Its
    bifurcation end is exact, β₀ = √(C/K(λ)), where the hair zero mode's gauge-dressed norm vanishes; the (t, p)
    system on the physical slice gives the threshold to within 11 %.
  - `…/subcritical_mixing_2026-10-16/` (22/22). On the subcritical and second-potential branches the threshold tends
    to β₀ iff the hairy branch is thermodynamically stable near the bifurcation; on g₄ = −3 there is no threshold near
    it. The (t, p) system is a lower bound everywhere but not an approximation on the unstable branches, and with
    β_E > 0 the corner fails on A_pp > 0 saddles too.
  - `spectral_route_2026-09/notes/covariant_contours_2026-10-15/` (45/45, refereed). Gauge-covariant (per-k)
    contours along the signature path. The physical factor converges at every θ < π in every gauge with β ≠ 1. The
    Lorentzian end is neither V₊ ⊕ iV₋ (not even modulo gauge) nor the geometric slice. The 18 Sep reading, that
    the observer polarisation is the Euclideanisation, fails (theorem CC05.e; banners on the 18 Sep file and below).
  - **For the programme.** Nothing here is bundle-specific (7 Oct screen).
    - λ = −½ follows from the closure premise, "low-energy gravity is GR with the minimal gauge", and its value is
      unobservable on shell.
    - (P) forces the conformal sign that the type uses only under full diffeomorphism invariance. For TDiff
      (unimodular) it is vacuous, and for WTDiff it gives the degenerate λ = −1/n, so both leave a (6,3)-type
      field-space metric (REPORT D5).
    - The sign's contour reading holds for Λ ≤ 0, not for Λ > 0.
    - `spectral_route_2026-09/notes/dynamics_blueprint_2026-10/SPEC.md` carries these as changes to K1, K4 and J9 and
      a new screening rule R6 (16 Oct). A remark for the restatement, rem:sign, was applied on 16 Oct
      (`restatement_paper/checks/sign_reading_2026-10-16/`; 41 pp).
    - **Closed (16 Oct).** The author agreed to close the λ line once this update landed. The main effort returns
      to the numbers layer, the outer theory's jobs J1–J9 in `SPEC.md`; no further window, contour or
      matter-window tests are planned.
- **Door 0: causal fermion systems (16 Oct, refereed).** (`spectral_route_2026-09/notes/door0_cfs_2026-10-16/NOTE.md`.)
  The first numbers-layer step after the λ line closed, under strict K2. **CLOSED (tested):**
  - every worked vacuum with observed chirality carries a gauge-neutral ν_R, which strict K2 forbids;
  - without that asymmetry, CFS's own (declared) selection rule returns exactly the Pati–Salam group with a vector
    U(1), left–right symmetric with g_R = g_L, so W_R would be as light as W;
  - nothing in it is specific to the bundle (S4), and its couplings are free regularisation parameters. Whether
    gravity needs the asymmetry is contested by two 2026 preprints.
  - The blueprint now marks door 0 OPEN-GENERIC. With it, every concrete outer-theory route under strict K2 is
    closed or has a low prior; the remaining doors are H8 and the untested low-prior rows.
    - *28 Oct (obstruction audit, `spectral_route_2026-09/notes/obstruction_audit_2026-10-28/NOTE.md` §4 item 2): that
      leaves out the OPEN-GENERIC survivors, which work but derive nothing from the bundle. They include the separated
      reading, 4D non-supersymmetric PS or SO(10) with tensor-only Higgs fields, and IKKT branes.*
- **Door H8, first way: unitary representations of Spin(6,4) beyond the minimal one (16 Oct, refereed;
  committed 21 Oct).** (`spectral_route_2026-09/notes/door_h8_unitary_reps_2026-10/NOTE.md`, with its exact checks in
  `working/`.) The blueprint had left this door as the one bundle-specific way for so(6,4) to act on matter linearly
  and healthily. **CLOSED (theorem) for scalar matter; the fermion residue is OPEN-GENERIC.**
  - Scalars, in every unitary representation: the mass operator is only K-invariant, so the lowest rung's mass is a
    free parameter that no symmetry sets to zero (loops would shift it by the heavy scale). The algebra so(6,4) has
    no colour-singlet SU(2)_L doublet, so there is no Higgs-like Goldstone boson either. This covers the bidoublet
    and the (10,1,3).
    - *28 Oct (obstruction audit §0 item 5(c)): this closes the door by the blueprint's pre-set criterion, an
      unprotected tuning. That criterion is naturalness, which the record does not apply to the separated reading:
      its Higgs mass is just as unprotected (H8N l.56–57, l.484–488). If it is dropped as a screen, the scalar sub-door
      is OPEN-GENERIC. That is the author's call.*
  - Fermions: the centre ℤ₄ (ω² = c) makes every fermionic tower chiral, so the families must be an index between
    towers. That can be met for any number of families, but generically: a left–right Pati–Salam model with
    vector-like heavy fermions has the same content.
  - The Standard-Model K-types occur in no discrete series and in no good-range A_q(λ), only in representations with
    small infinitesimal character.
  - The note proposes splitting the blueprint's H8 row into three sub-doors. Applied on 20 Oct (committed 21 Oct): the
    blueprint's §3.1 now has the three sub-doors, and §0, §2.3, §3.2 item 5 and §8 carry dated notes.
- **The higher-level heterotic route under strict K2: a feasibility count (16 Oct, refereed; committed 21 Oct).**
  (`spectral_route_2026-09/notes/heterotic_level4_count_2026-10/NOTE.md`, with its scripts `hl_*.py` and their run-1
  logs.) It takes up the one string class the record had left open (the 14 Oct survey's k ≥ 4 row; `SPEC.md` K2).
  **FEASIBLE, narrowly, and only through diagonal breaking.**
  - Strict K2 makes every Pati–Salam level odd (a level-matching theorem, with kL = kR from left–right parity), so the
    record's level 4 is excluded in every construction. At level one the gauge algebra is forced up to SO(10)₁, with a
    tachyon.
  - At odd levels every orbifold-point realisation closes: the (10,1,3) has weight at least 9/8, too heavy to be
    massless.
  - Breaking several factors to the diagonal reopens a thin window. In the best case, levels (5; 5, 5), the (10,1,3)
    can reach weight 23/24 with parent central charge 19 of 22. No such model has been built.
  - The referee rejected the first draft, whose verdict was CLOSED; its finding F13 (diagonal breaking) reversed it.
    The blueprint (§2.5, H11† row, §5 item 3, §8) and `SPEC.md` K2 carry it since 20 Oct (dated notes; committed 21 Oct).
- **Test KS: the null-direction space's own signature (16 Oct, frozen, refereed before the freeze, run;
  committed 21 Oct).** (`spectral_route_2026-09/RESULTS_2026-10-16_testKS_null_direction_signature.md`, frozen 0e5e90b2,
  run 1; the referee report, its disposition and the dry runs in `spectral_route_2026-09/notes/test_ks_2026-10-16/`;
  script `scripts/ks_check.py`, records `results/ks_check_run1*`.) The question, asked of the 27 Sep Kaluza–Klein line:
  are its Pati–Salam gauge fields healthy with the metric the fibre itself gives N? **EXIT S (SEPARATED).**
  - The fibre gives N a conformal class of signature (5,3). In it the gauge fields of one sphere factor are ghosts
    (SU(4) in the record's (7,7) convention, SU(2)_L × SU(2)_R in the other), and the spin-2 tower is tachyonic and
    unbounded below. Pati–Salam-invariant fluxes, warping and dilatons do not change this.
  - Healthy gauge fields need a declared Riemannian Pati–Salam-invariant metric on N, with a free radius ratio. It is
    neither in the fibre's class nor Lorentz-invariant, so the KK line is the separated reading in geometric form.
  - Every other way to remove the indefinite sign also removes Pati–Salam: a Euclidean base gives SO(9), the ADM
    supermetric SO(5), and λ ≥ −¼ gives SO(7) × SO(3) or SO(6) × SO(3). The remaining way is the majorant itself.
  - The revision made after the referee was not refereed again.
- **The vacuum-bit idea loop (16–18 Oct, exploratory, each iteration refereed; committed 4299815).**
  (`spectral_route_2026-09/notes/vacuum_bit_loop_2026-10/`: `README.md` for the status, then `TARGET.md`,
  `SCREENS.md`, `CLOSED.md`, `LEDGER.md` and `iterations/ITER_01.md`–`ITER_06.md`.) The author's option 3, a new
  framework for the dynamics, aimed first at its smallest target, the vacuum bit (D5). Ideas are screened against
  everything the record has closed, and only a survivor earns a frozen computation.
  - Six iterations, 39 ideas, **no survivor**: each is closed by the record or by the loop, model-building, or a
    reformulation (`LEDGER.md`).
  - The furthest it got: three heavy su(8)-current exchanges, (15,1,1) + (1,1,3) + (15,1,3), give a tree-level window
    that turns the bit into the sign of a declared coupling combination η_eff (iteration 4). No bundle source fixes
    that sign (iteration 5, frozen), and the widest-window principle selects the entangled point E (iteration 6).
  - The open seeds are model-building, and a strategy review of the loop is suggested. The η_eff question led to the
    one-loop tests of 18–20 Oct below.
- **What only the bundle forces, and what of it is observable (18 Oct, refereed; committed 3fe41d8).**
  (`spectral_route_2026-09/notes/bundle_predictions_2026-10/NOTE.md`.) **Nothing observable is bundle-only.**
  - λ = −½ and left–right parity as spacetime parity have no observable consequence, and the de Sitter sign is not
    claimed in the adopted reading. The neutrino masses, 0νββ and the absence of gauge-mediated proton decay are
    generic, and reading N's exact baryon number is shared with the spectral Pati–Salam model.
  - Strict K2 forces breaking through a triplet, which leaves topological ℤ₂ strings. They are a conditional
    gravitational-wave handle, diluted in the record's declared histories and shared with any Pati–Salam model broken
    by triplets. The one falsifier criterion, any R-odd state, restates a declared input.
  - DESI's newest Σm_ν bounds squeeze normal ordering itself, not the declared packages; under the record's rules
    DESI cuts no band.
  - The same commit applied the record errata the note found, each as a dated note beside the text: the reheating
    prefactor and a string-bound label in the 29 Sep topology and cosmology scoping (T_RH ≲ 2.1 × 10¹² GeV at
    H_inf = 10¹³ GeV, not 4 × 10¹¹), and the DESI citations in the 10 Oct cosmology brainstorm. Test DIP's erratum
    sits below its frozen marker, with the prefix unchanged. No verdict changes.
- **Non-additive spectral functionals, and the bidoublet loop's tilt (18 Oct, refereed; committed 8bc3f29).**
  - The scoping (`spectral_route_2026-09/notes/nonadditive_spectral_2026-10/NOTE.md`, exploratory): on the strict-K2
    linear arena no candidate fixes the vacuum bit. With the Dirac blocks off, constant fields and no gauge
    background, any functional of the finite Dirac spectrum, additive or not, is U(8)-invariant, so it can supply the
    rank-one (Li) sign but never η_eff; strict K2 excludes the cone. What is left must break U(8) through
    Pati–Salam-specific structure: the gauge connection, the Higgs bidoublet's own loop (never computed in the record)
    or declared Dirac Yukawas.
  - The bidoublet-loop tilt (`spectral_route_2026-09/notes/bidoublet_tilt_2026-10/NOTE.md`; frozen protocol
    `working/BT_FROZEN.txt`, run 3): **REGULATOR-INDEPENDENT.** The complex bidoublet's own one-loop potential favours
    D5 over the entangled rank-one point in all 14 regulators tried, by a concavity theorem (its fluctuation operator
    is affine in H's weak marginal). The tilt is small, 1–7 % of b, and the gauge sector's cutoff tilt is 31–1300
    times larger with the wrong sign, so it does not decide the bit.
- **The total one-loop tilt on the rank-one orbit (18 Oct, frozen, refereed; committed a9c3383).**
  (`spectral_route_2026-09/notes/rankone_orientation_2026-10/NOTE.md`; frozen protocol `working/RO_FROZEN.txt`.)
  **POSITIVE** in the mass-independent reading, with the spectral action as an MS-bar boundary condition at the
  cutoff: the total tilt favours D5 in all 12 frozen cases, η_eff = +0.027 to +0.075 (0.097 b at the reference point),
  and D5 is the minimum of the whole rank-one orbit.
  - The gauge sector carries the sign, independently of the gauge parameter. The 22 Sep QFT panel's (P2's) favourable
    decuplet–sextet mass split and its unfavourable gauge legs are one field rescaling, and they cancel at the vacuum.
  - Under a positive momentum cutoff the Λ² gauge term still dominates with the wrong sign (−0.95 b at Test M), so
    the cutoff reading is unchanged.
  - Found in passing: P2's complex-bidoublet engine used y_D = g/√2, where the record's normalisation needs y_D = g.
- **The end-to-end vacuum test, for one family and for three (18–19 Oct, frozen, refereed; committed a9c3383 and
  1d7aeb5).** The declared U(8)-symmetric rank-one sector (the su(8)-adjoint exchange at one coupling κ) together with
  the full one-loop MS-bar potential, on the whole linear arena.
  - One family (`spectral_route_2026-09/notes/vacuum_e2e_2026-10/NOTE.md`; frozen protocol `working/E2E_FROZEN.txt`):
    **FAIL (b).** At the reference coupling κ_ref = 1.07, D5 is not the global minimum in any configuration; the point
    that beats it is the symmetric point (a pointer added on 20 Oct). At next-to-leading log a band of about
    [1.01, 1.063] survives, with κ_ref outside it. Fixed order and leading log differ by the threshold potential V₁(w),
    not by large logs.
  - Three families (`spectral_route_2026-09/notes/vacuum_e2e_3fam_2026-10/NOTE.md`; frozen protocol
    `working/E3F_FROZEN.txt`, refereed in three passes): **the record texture is OUTSIDE; the class is
    HIERARCHY-DEPENDENT.** Families enter as shapes, not as a number (Tr Y_M†Y_M = 8g² summed over families), so the
    record texture, with one dominant family, is the one-family model, and κ_ref lies above its band by 0.0035–0.008.
    Of 14 record-class textures, 8 admit κ_ref, 2 depend on the treatment and 4 exclude it. What survives every
    reading is one heavy state misaligned with the top family, at about the two-loop yardstick. This supersedes the
    one-family note's illustration with three equally coupled families.
- **The end-to-end test with no tree mass: a Gildener–Weinberg reading (19–20 Oct, frozen, refereed; committed
  e859c6e).** (`spectral_route_2026-09/notes/vacuum_gw_2026-10/NOTE.md`; frozen protocol `working/GW_FROZEN.txt`, runs
  1–2; refereed in two passes.)
  - **INSIDE** on the frozen arena, the Majorana field H with the bidoublet held at φ = 0. D5 is the first direction
    whose running quartic reaches zero, and at κ_ref it is the Gildener–Weinberg vacuum, inside the bands
    [1.0331, 1.0963] (one RG step) and [1.0075, 1.1019] (resummed). The upper edges are the EFT ceiling; below the
    bands a colour-breaking state goes first or wins on energy.
  - **On the declared sector's full scalar space the answer changes** (referee M3). With classical scale invariance for
    the bidoublet too, the doublet that D5 leaves massless runs tachyonic, and a mixed D5-plus-doublet direction goes
    flat first at every κ checked, so the doublet would condense at the PS scale. Holding φ = 0 needs a declared
    bidoublet mass of at least about 8 × 10⁻³ μ₀², which feeds an H mass comparable to the whole GW depth.
  - So it is model building: the exchange and classical scale invariance are declared, with a bidoublet mass on top.
    The generated Majorana scale depends exponentially on the declared κ, so it is not a test.
  - The two follow-ups below settle it on the full scalar space ("Where the vacuum line stands", below).
- **The Gildener–Weinberg test with the bidoublet in the arena (20 Oct, frozen, refereed; committed cedea52).**
  (`spectral_route_2026-09/notes/vacuum_gw_bidoublet_2026-10/NOTE.md`; frozen protocol `working/BD_FROZEN.txt`, not
  committed before the run, by the author's decision; run 1 in three parts; refereed in two passes.)
  - **Case (a), classical scale invariance for H and φ: PHI0-NOWHERE.** The doublet that D5 leaves massless runs
    tachyonic at once below μ₀ at every κ, so a mixed direction goes flat before D5. The vacuum is D5 plus that
    doublet for κ = 1.010–1.070, with electroweak symmetry broken at |φ| = 2.8–4.5 × 10¹⁴ GeV, and the
    colour-breaking C4 decuplet plus the doublet for κ = 1.000–1.0075. From κ = 1.100 there is no GW vacuum inside the
    EFT.
  - **Case (b), a declared bidoublet mass with H massless at μ₀: RESCUED on [1.07, 1.1019].**
    - The frozen band reached down to 1.010. The diagnostic P1, defined before it was run, found that the frozen starts
      missed a deep mixed valley below 1.07.
    - The mass that makes D5 the vacuum is of order the scale where the full space goes flat (m_φ ≈ 0.3–0.65 μ₁).
    - For κ ≤ 1.07 the H mass that this mass induces outweighs the whole GW depth. So the declared mass, not
      dimensional transmutation, sets the PS scale.
  - Model building throughout.
- **The exchange on the whole right-handed density, and a light top doublet (20–21 Oct, frozen, refereed; committed
  cd11491).** (`spectral_route_2026-09/notes/vacuum_gw_fulldensity_2026-10/NOTE.md`; frozen protocols
  `working/S1_FROZEN.txt`, `working/TV_FROZEN.txt` and `working/S23_FROZEN.txt`, none committed before its run, by the
  author's instruction; refereed: 3 MUST-FIX, 6 SHOULD-FIX and 12 MINOR, all applied.) The idea tested: coupled to the
  Dirac block as well as the Majorana block, the su(8) exchange might order the doublets with the same κ that orients
  D5.
  - **Step 1, the tree-level doublet ratio: FLIP-ABOVE-WINDOW.**
    - The record's spectral quartic is the full trace b Tr(M†M)², whose Dirac–Majorana cross term is 4, not the 2
      the idea assumed.
    - So at D5 the up-type (top's) doublet stays the heavier one in the whole window: k_u/k_d = (4 − κ)/κ, with the
      flip at κ = 2.
    - The bottom's doublet is no longer massless (k_d = κg² per unit T).
  - **The vacuum check, run on the author's redirect: DOUBLET-DEEPER.** In either coupling (Majorana-only or full
    density), a declared mass that makes the top's doublet massless at D5 destabilises D5:
    - at tree level, with an SU(2)_R-invariant H mass, at every κ in the window and for any added bidoublet quartic:
      the doublet's own condensate is 3–1600 times deeper, and D5 is a saddle along its radial valley and along its
      SU(2)_R orbit;
    - in the GW case (κ = 1.00, 1.07, 1.10): the doublet's vacuum is more than 40 times deeper at every scale where
      it has one, and the induced H mass removes D5's GW point.
  - **So the exchange route cannot supply the vacuum-bit loop's light up-type doublet** (`TARGET.md` §4) by tuning
    its mass.
    - Not tested: a declared term that makes the up-type doublet the lighter one at D5, or one that breaks SU(2)_R
      in the H sector.
    - Steps 2–3 (`S23_FROZEN.txt`) were frozen but not run, by the author's decision.
  - **Outside the frozen check: the bottom's doublet passes.** D5 stays global with it tuned light at κ = 1.05 and
    1.07, though not at 1.10. That is the doublet wall's world, with no top mass.
  - Model building throughout. The vacuum-bit loop's `LEDGER.md` carries its line ("Taken up outside the loop").
- **The exchange on the whole Weyl density: a quick tree-level check (21 Oct, frozen, refereed; committed 21 Oct).**
  (`spectral_route_2026-09/notes/vacuum_su16_exchange_2026-10/NOTE.md`; frozen protocol `working/SU16_FROZEN.txt`, run
  once; refereed in two passes: 1 MUST-FIX, 7 SHOULD-FIX and 12 MINOR, then 0, 1 and 7, all applied.) The object is the
  vacuum-bit loop's I5-01b mode (b): the su(16)-adjoint exchange on all 16 Weyl fermions, declared with compact kinetic
  terms. The question: can one exchange supply both the rank-one sign and the doublet ordering?
  - **Ordering: RIGHT-IN-WINDOW.**
    - One coupling flips both at κ = 1. So in the window 1 < κ < 16/15 the up-type (top's) doublet is the lighter one
      at D5.
    - κ_ref = 1.07 lies outside the window, and the exchange gives no orientation on the φ = 0 arena (η_eff = 0).
    - The flip runs through the exchange's L–R block. With the bundle's SO(6,4)-invariant kinetic terms those
      components are ghosts, and the ordering does not flip.
  - **Depth: DOUBLET-DEEPER, and MARGINAL at κ = 1.**
    - The tuning: a tree H mass, and a common bidoublet mass that makes the up-type doublet light at D5.
    - Then that doublet's own vacuum is deeper than D5 throughout the window, by 2(4 − 3κ)²/((16 − 15κ)(4 − 2κ)).
      That is 1.12 at κ = 1.01, rising to 7.2 at 1.06.
    - The two tie only at κ = 1, where the quartic is a pure double trace that cannot tell the two condensates apart.
    - Tuned massless, D5 is a radial saddle; merely light, it is at best metastable. The deepest state on the 80
      fields is a pure doublet condensate.
  - **Beyond this exchange.**
    - The same holds in the whole uniform exchange class and in Q9's family. The evidence is the referee's scan of the
      class and an exact formula for the family.
    - One more declared input lifts it: an extra bidoublet quartic, or an L–R-block coupling of its own. The latter
      runs against the bundle's sign for that block.
  - Model building throughout.
- **Where the vacuum line stands (21 Oct; the bookkeeping is an inference from the refereed tests above).** The
  18–21 Oct tests took the vacuum-bit loop's furthest seed, the declared su(8)-current exchange (iteration 4), and
  built it out. Measured against the restatement's declared inputs (its Conclusion, (i)–(vii)):
  - **(i), the Majorana vacuum, is traded, not removed.** A declared exchange coupling in a band makes D5 the vacuum
    of the Majorana arena:
    - narrowly, and below κ_ref, with a tuned mass (the end-to-end tests);
    - robustly, with κ_ref inside, as a Gildener–Weinberg vacuum when the bidoublet is held at zero.
  - **(ii), the doublet splitting, stays an independent requirement.**
    - At D5 the spectral action makes the up-type (top's) doublet the heavier one for every positive cutoff function
      (the restatement's `prop:doublet`), just as it disfavours the Majorana shape for every ghost-free admissible cutoff at φ = 0
      (`thm:lock`).
    - The exchange does not reverse that ordering inside its window, even on the whole right-handed density.
    - On the whole Weyl density (the su(16) exchange, declared with the healthy sign for its L–R block) it does
      reverse it, at κ = 1 together with the shape, through that block. With the bundle's SO(6,4) kinetic terms the
      block's components are ghosts and it does not. Even so, a mass-tuned light top doublet's vacuum is then deeper
      than D5 throughout the window (tree level; `notes/vacuum_su16_exchange_2026-10/`).
    - Implementing (ii) as a declared mass that makes the top's doublet light destabilises D5 (the full-density test).
    - What could supply (ii) here is a declared term that makes the up-type doublet the lighter one at D5 and keeps
      D5 stable once that doublet is tuned light (k_u² < 16Qd at D5), or one that breaks SU(2)_R in the H sector.
      The su(16) exchange, with the compact sign for its L–R block, makes the up-type doublet the lighter one but
      does not keep D5 stable. Either way that is one more declared input.
  - **(v)'s m_R tuning is replaced by dimensional transmutation only on the bidoublet-free slice.** On the full scalar
    space the Gildener–Weinberg reading needs a declared bidoublet mass. For κ ≤ 1.07 that mass then sets the scale;
    only near the top of the band is the vacuum still mostly generated (the bidoublet test).
  - **So no input is removed, and the exchange route is closed for the Standard Model vacuum** within the
    mass-tuning class.
    - The orientation half of the bit leans the right way under bosonic effects in the mass-independent reading: the
      one-loop tilt, the bidoublet loop and the GW ordering.
    - The doublet half is the harder one, and its obstruction is depth.
      - In the uniform exchange class and in Q9's family, wherever rank one is favoured, a mass-tuned light top
        doublet's own vacuum is at least as deep as D5 (k_u² ≥ 16Qd, equal only at su(16)'s κ = 1).
      - Across each window D5's quartic falls from the double trace alone to zero, while the top portal and the
        doublet's quartic stay O(g²) (the full-density and su(16) tests).
  - **The screen this leaves for any future proposal:** it must make the up-type doublet light at D5 while D5 stays
    stable. With an SU(2)_R-invariant H sector, that means the up-type doublet must be the lighter one at D5 and
    k_u² < 16Qd (the full-density and su(16) tests). It must do this using something other than a positive
    fermion-induced functional (`SPEC.md` J3, notes of 21 Oct).
- **Quantum gravity from the screening rule R6: a scoping and Test QG-I (20 Oct, refereed; committed 21 Oct).** Both take
  λ = −½ and R6 as given and test neither.
  - The scoping (`spectral_route_2026-09/notes/qg_bundle_scoping_2026-10/NOTE.md`): R6 picks one relation in each of
    three known classes of quantum gravity and is a renormalisation condition at one scale, not RG-invariant. The
    PS-breaking field cannot be the only source of the Planck mass (CLOSED, argued). R6's only observable is r = 8/N²,
    if the scalaron of a declared outer R + R² + C² sector is the inflaton; that route, QG-I, was ranked first.
  - Test QG-I (`spectral_route_2026-09/notes/test_qg_i_2026-10/NOTE.md`; frozen, run once): **NEEDS-D5-EXTENSION.** At
    the record's conformal coupling D5 does not survive scalaron inflation: in the matter frame the curvature mass is
    X_J = 76–82 times the Gildener–Weinberg tolerance at the pivot exit (FAIL line 1.55; the scoping's 1.02 was an
    Einstein-frame slip). The route survives only with a PS curvature coupling off the conformal value (a new declared
    input), and then needs the D5-during-inflation computation and leptogenesis at T_RH ≤ 4.7 × 10¹⁰ GeV, neither
    done. The data label, registered beside the verdict: P-ACT-LB-BK18 EXCLUDED at Anselmi–Bianchi–Piva's leading
    order (n_s = 1 − 2/N); CMB-SPA CONSISTENT.
    - *Corrected later on 20 Oct, from ACT's released chains (the NOTE's post-run addendum, which changes no frozen
      label).* EXCLUDED holds with the exact Starobinsky spectrum too (s = 3.25–3.40; every point of the Higgs window
      EXCLUDED, one only at the edge), so the frozen approximation was lenient by 0.2–0.25. Without lensing and BAO
      (P-ACT-BK18) the point is TENSION, so only CMB-SPA, which has no released chain, gives CONSISTENT. This entry
      first said "at the EXCLUDED/TENSION boundary" for the exact spectrum and "CMB data alone give CONSISTENT".
  - Test QG-I's record updates U1–U6 went in the same day as dated notes: in the scoping, in §3.3 of the 29 Sep
    topology and cosmology scoping and in J9 of the blueprint's `SPEC.md`.
- **Door H3, non-local rules (20 Oct, frozen before any check, refereed once; committed 33fb29d; propagated
  24 Oct).** (`spectral_route_2026-09/notes/door_h3_nonlocal_2026-10/NOTE.md`, with its checks and the referee's in
  `working/`.) It settles the loophole that the blueprint's referee found in the naturality theorem: a field built
  from the metric with the light-cone (Pauli–Jordan) kernel. **CLOSED (data), given 𝒦.**
  - Q1, does a non-linear natural rule have the light-cone linearisation? **YES on a restricted domain.** The
    displacement between the past and future harmonic coordinates of a spacetime that is flat outside a compact set
    has exactly that linearisation. It is not universal (it has no extension to cosmological or radiating
    spacetimes), and it needs a fundamental length.
  - Q2, does a field with no initial data of its own count as a propagating gauge boson? **NO.** For every rule that
    is differentiable at flat space, local or not, the linear field strength reaches at most two fixed directions of
    the Lie algebra and vanishes for static sources (Proposition 1). Each non-abelian Pati–Salam factor needs three,
    so the sub-door reduces to H5.
  - All three H3 sub-doors are now closed or generic. Outside them stay the non-regular rules (H4, untested) and the
    other ontologies (H11†, H10, door 0); the record's answer remains the separated reading. *3 Nov: H4 is now CLOSED (data), given 𝒦 (`spectral_route_2026-09/notes/doors_h4_h7_scoping_2026-11-03/NOTE.md`).*
  - Its record updates (§7) went in on 24 Oct as dated notes: the blueprint's door table, §2.1, the counts (now
    16 closed, 8 model building, 4 open-generic, 4 untested), §3.2, §3.3 and §6, and the naturality note's §4.
- **The su(16) Gildener–Weinberg race on the 80 fields (21–22 Oct; another session's test; frozen, run once, not yet
  written up or refereed; committed as found in 01e6e3a).** *15 Nov: completed and written up (`spectral_route_2026-09/notes/vacuum_su16_gw_race_2026-10/NOTE.md`; run 1's failed point rerun, verdict BAND), and refereed as part of Test Q9-GW (Q9GW-FAIL-B), entered under "Since 2 November".*
  (`spectral_route_2026-09/notes/vacuum_su16_gw_race_2026-10/working/`: `RACE_FROZEN.txt`, the scripts and run 1.)
  - The question, option 3(b) of the 21 Oct stock-take: at κ = 1 the su(16) exchange's tree potential is a pure double
    trace, so every direction is degenerate at tree level and the running alone decides. Does D5 go flat first, and
    does the up-type doublet stay heavy enough? The exchange is declared with the compact sign, against the bundle's
    SO(6,4) sign, so this is model building.
  - Run 1's verdict (rule R5) is **INCOMPLETE**: the grid point κ = 1.04 has no result.
  - Its labels: OTHER-FIRST from κ = 1.000 to 1.015 (a vacuum other than D5 is reached first, as the GW test found for
    the H sector at κ = 1); NOT-GLOBAL at 1.0175; D5-GW from 1.018125 to 1.056875; NO-GW at 1.0575 and 1.06.
  - Read as it stands, D5 does not win the race from the symmetric start, only inside a band of κ. Nothing here is a
    result until the folder has a NOTE and a referee read.
- **Toward submission: the papers (21–24 Oct; committed ad44222, b636e76, 95becf1 and 72c7629; pushed 24 Oct).**
  `PAPERS.md` has each paper's status, and the `submission` context pack gathers the files.
  - **The readiness pass (21 Oct)** (`spectral_route_2026-09/notes/paper_readiness_2026-10-21/READINESS.md`, with the
    three reviewers' reports in `working/`). None of the three papers was ready to post; every blocker was fixable,
    and none needed new mathematics. It lists the decisions only the author can make: public evidence, authorship and
    the statement on language models, the posting order, Reading A's role, the overlap, the vacuum option, arXiv
    categories and an endorser. Its list of stale record lines (§3) was applied on 24 Oct.
  - **The gauge-metric paper's submission version (21 Oct; b636e76).** 31 pp, ancillary 136/136, refereed, with the
    author line, a one-paragraph abstract, Austermann's correction notice and no-go, and a statement on the use of
    language models (`gauge_metric_paper/README.md`; the change record in `submission_draft_2026-10-21/`, the fourth
    version in `before_2026-10-21/`). Not yet posted.
  - **The restatement's submission draft (22 Oct; 95becf1)**, a copy in
    `restatement_paper/submission_draft_2026-10-22/` (`CHANGES.md`); `restatement.tex` is unchanged. Batch 1 holds the
    readiness items that need no decision, batch 2 the overlap default (Section 2's proofs cited to the gauge-metric
    paper, which must then be posted first) and batch 3 the fixes of an independent referee read, which includes the
    referee pass on `rem:sign`. 41 pp.
  - **Reading A split into three documents (22–24 Oct; 72c7629)**, readiness decision 4, option A
    (`spectral_route_2026-09/paper_reading_A_split_2026-10-22/SPLIT.md`):
    - fg, *The finite geometry of the Lorentzian metric bundle: reconstruction and Lorentzian composition* (29 pp);
    - the lock, *The spectral action and the Standard Model vacuum: the correlated image, a gauge-kinetic lock and
      boundaries* (21 pp);
    - the record, *Dynamical tests of the finite geometry of the Lorentzian metric bundle: a research record* (39 pp,
      dated as of 28 Sep, for arXiv only).

    `tools/split.py` builds them from the committed Reading A, which stays unchanged. Each was cleaned and refereed,
    and the referees' fixes are applied; the lock's overlap with the restatement (its M1) is the author's call.
    `tools/freeze.py` makes the cross-paper references literal for posting (`frozen/`; all checks pass). The
    re-pointing of the restatement's Reading A citations is planned (`RS_REPOINT_PLAN.txt`), not applied.
  - **The evidence archive (decision F1; 24 Oct)** (`…/paper_reading_A_split_2026-10-22/ARCHIVE_PLAN.txt`). One Zenodo
    deposit for fg, the lock, the record and the restatement, with the committed Reading A: 1,104 files and 211 MB,
    each byte-identical at its repository path, under CC BY 4.0, with a DOI reserved before the papers cite it. D1–D14
    are decided except D13 and a few smaller points. Nothing is built or uploaded. The restatement's edits that cite
    the archive (App. B's preamble, rows A24, A25 and A29) are decided and wait for the DOI.
  - **Still the author's:** the posting order and an endorser; the Cartan paper (`[Finite]`: post it before fg, or
    drop fg's three citations); a Zenodo account and an ORCID; which paper owns the lock theorem; and whether option
    (a) for the vacuum is final, as the record favours.
- **The 25–27 Oct notes on the dynamics** (all in `spectral_route_2026-09/notes/`; committed c74d5e3, 0044f8d,
  9586362, 766e264 and 28d1672). The obstruction audit (next entry) checked them, and its corrections went in as dated notes.
  - `old_ideas_audit_2026-10-25/NOTE.md` (25 Oct; unrefereed agent reports): no old idea revives, and few open leads
    are specific to the bundle.
  - `premise_audit_2026-10-25/NOTE.md` (25 Oct; unrefereed): relaxing strict K2 to K2′ reopens no route specific to
    the bundle. Of the 13 items it touches, 8 stay closed on other grounds, 3 reopen as OPEN-GENERIC, 1 widens and 1 is
    lost: the falsifier criterion. Under K2′ the killing moves to J2.
  - `partner_slope_lemma_2026-10-25/NOTE.md` (25 Oct; refereed): see the audit entry.
  - `framework_design_2026-10-26/NOTE.md` (26 Oct; its §7, §8 and Test SPS-0 refereed): five axioms and a two-layer
    shape; both seeds CLOSED-BY-RECORD. Test SPS-0, gauge–Yukawa asymptotic safety in an SU(4) toy
    (`spectral_route_2026-09/RESULTS_2026-10-26_test_sps0.md`; frozen): A NO GAUGE FP, B OUTSIDE CONTROL, C C-D5, NOT
    PREDICTED. *3 Nov: Test SPS-F (`safe_ps_full_2026-11-02/REPORT.txt`; frozen, refereed) runs the full content:
    SPS-F-DEAD with residue (FD §9.7).*
  - `counting_route_2026-10-27/NOTE.md` (27 Oct; unrefereed): N_gen = 3 cannot come from a 2-primary anomaly (an [I]
    step). Its Test B7.1 (`spectral_route_2026-09/RESULTS_2026-10-27_test_b71.md`; frozen, unrefereed) is B7.1-OK: the
    gauged left–right parity that the one-step m_R value needs is anomaly-free, in both of its forms and for every
    N_gen.
  - `constraint_sector_2026-10-27/NOTE.md` (27 Oct; unrefereed): closed by the record and the literature; half (I) is
    door H9, closed by a theorem. The audit regraded half (II) OPEN-GENERIC at best.
  - `superspace_scoping_2026-10-27/NOTE.md` (27 Oct; refereed): CLOSED. In GR the negative directions give one clock,
    not four, and SM-invariant functions on the fibre's tangent space are PS × D-invariant.
  - `dynamics_last_round_2026-10-27/NOTE.md` (27 Oct; unrefereed): nothing in the round sources the dynamics. Door
    H10's concrete candidate, T₂,₄,₆, is empty (its image is su(8,8)); discrete quantum gravity is screened and closes;
    an orbit-blindness lemma; and, for door H17, NAS Fact 1 rules out η_eff from its U(8)-invariant part under
    Fact 1's conditions, though not the Li sign (the audit's §3 item 7).
  - Not entered: the GU audit (left out of the record by the author's choice; committed 13 Nov, 503fa39, with the
    rest of the GU material) and the specialness audit (refereed; committed on its own on 29 Oct, after this entry).
    *14 Nov: the specialness audit now has its own entry, "How special the kinematic match is", at the end of this
    block.*
- **The obstruction audit (28 Oct; three audits and a referee; corrections applied; committed 685e0fa, pushed 28 Oct).**
  (`spectral_route_2026-09/notes/obstruction_audit_2026-10-28/NOTE.md`, with the reports in `working/`.) The author
  asked whether the dynamics obstructions actually apply, and whether options had been closed by mistake.
  - **The obstructions hold.** No error was found in the theorems (naturality, the zero centraliser, Trap 1, the
    centre theorem, level parity, the lock, Schur, the f₀ lock) or in strict K2's consequences. One stated result is
    overstated: "η cannot cross zero ... to all orders" holds at one loop, given the spectral boundary data. P4 had
    flagged it on 23 Sep.
  - **The summaries had drifted.** About twenty issues, at over fifty citing lines, were of three kinds: results
    applied outside their hypotheses, corrections never propagated, and screen verdicts filed as "closed". They were
    corrected on 28 Oct as dated notes in the blueprint, SPEC, here, the premise audit, the framework-design and
    last-round notes, and the vacuum-bit loop's files.
  - **Grades changed:**
    - door H8's majorant reduction → MODEL-BUILDING;
    - door H14 → CLOSED (theorem);
    - added fermions on the cone → MODEL-BUILDING, if the cone is admissible;
    - relaxation of η, and gauge–Yukawa asymptotic safety at full content → untested; *2 Nov: relaxation of η is MODEL-BUILDING (scoped 31 Oct: `spectral_route_2026-09/notes/early_universe_selection_2026-10-31/REPORT.txt` l.41–59; OA gap sweep Part 4).* *3 Nov: gauge–Yukawa asymptotic safety at full content is SPS-F-DEAD with residue (fixed order; `spectral_route_2026-09/notes/safe_ps_full_2026-11-02/REPORT.txt`).*
    - the constraint sector's half (II) and holography → OPEN-GENERIC at best.

    None reopens a route that is specific to the bundle and lowers the input count.
  - **J2 is the one-step point of a line.** The SM data allow m_R from 4.5 × 10¹³ down to ~2 × 10⁶ GeV as the SU(4)
    breaking scale rises (two loops, the record's own engine). The weaker J2 opens only a costly, uncounted
    twisted-sector heterotic variant. *3 Nov: that variant is now counted: GAP5-DEAD under strict K2 (`spectral_route_2026-09/notes/gap5_twisted_g3221_2026-11-03/REPORT.txt`).*
  - **The necessary-conditions note.** Its N4 and §0 misstate the orientation's sign: the record's tests give it the
    right sign in the mass-independent reading, and the obstruction is reading dependence and size. It also applies
    the depth obstruction outside its class. That note was left to its own session.
  - **The partner-slope lemma** (`spectral_route_2026-09/notes/partner_slope_lemma_2026-10-25/NOTE.md`, 25 Oct,
    refereed): it holds exactly for one sector. Its extension "closed for any added fermion trace" is false on the
    cone, and holds on the linear arena for added (4̄,1,2)-type sectors.
  - **Three questions for the author:**
    - is the rank-one cone admissible under strict K2? The record answers both ways;
    - J2's one-step form;
    - is naturalness a screen? It decides door H8 for scalars.
- **The other 28 Oct notes** (all in `spectral_route_2026-09/notes/`).
  - `necessary_conditions_2026-10-28/NOTE.md` (unrefereed; committed 5dfe441): no candidate survives among eleven
    ideas, and its §1 (N1–N8) states what a dynamics would need. Use it with the audit's corrections (the entry above;
    the blueprint's §9.2).
  - `heterotic_gate_2026-10-28/NOTE.md` (refereed twice; committed 5dfe441): for (−1)^F c orbifolds of a
    supersymmetric parent at level (5;5,5), tree level is CLOSED. At one loop (argued, not computed) D5 is
    anti-selected in the generic case, and the two ways out (a tuning of 10⁻⁶ or finer, or a mixing from the string
    scale with Δ–Δ̄ F-terms) are model building. So the class as a whole is not closed; it is reduced to model building
    with declared conditions. *12 Nov (RR4 of the residue run-down, refereed): the note's one-loop "D5 is never first" (l.450-451)
    does not stand as written. In a reduced arena D5 is first at strong mixing (x = 0.05; at x = 0.10 in one case of
    three, by 0.7 % at most), at 25 to 7,000 times m_R; still model building. Dated corrections are in the note.*
  - `indefinite_trace_lemma_2026-10-28/NOTE.md` (refereed; committed 2adbcff).
    - NAS Fact 1 holds for every PS-invariant weight. So, at tree level on the strict-K2 linear arena (φ = 0, constant
      fields, no gauge background), a Y¹⁴ trace taken over a separate factor gives no η_eff, for any definition in
      the lemma's class. On the fibre's own spinor module the trace is the charged graviton, closed given H7. *3 Nov: also without H7 (`spectral_route_2026-09/notes/doors_h4_h7_scoping_2026-11-03/NOTE.md`, Lemmas F and G).*
    - The lock extends beyond a₄ within the lemma's conditions (S4)–(S6), among them a regulator that is a function
      of the total D² and a finite effective cutoff. Split or product regularisations escape it. On the cone the
      verdict holds within the lemma's class (B3 is tachyonic, B4 a regulator choice).
    - Not examined: the one-loop carriers with per-sector cutoffs. The definability of the (7,7) trace stays open as
      mathematics. *31 Oct: the carriers were examined (Test PSC; see "The untested spectral-action corners").*
  - `csdr_o14_2026-10/NOTE.md` (frozen and refereed; committed 29 Oct with the closure turn): the loop's seed O14,
    CSDR over N or N3, is CLOSED-NEW on N at C2″ (no embedding examined puts the vacuum on D5) and MODEL-BUILDING on
    N3. Its kill 2 was not reached.
- **The dynamics search is closed (29 Oct; the author's decision).**
  (`spectral_route_2026-09/notes/dynamics_blueprint_2026-10/NOTE.md` §9, refereed.) After the 28 Oct results the
  author closed the search for a dynamics that sets the vacuum bit, and with it lowers the input count, from the bundle
  or from a known framework added to it, without the answer being declared. No new theorem closes it. It is the
  author's decision, on the evidence of the record's map as the audit corrected it: closed, declared, or healthy but
  generic. Most of the closing is done by premises and screens, and under them the open target is narrow but not empty
  (the audit's §0 item 6).
  - **Three obstructions** (§9.1):
    - *blindness*: dynamics whose data are invariant under the accidental U(8), which maps D5 to its rank-one
      competitors, do not see the bit, and nor do principles that act through symmetry transformations. That covers
      spectral functionals with any PS-invariant weight (under NAS Fact 1's conditions, on the strict-K2 linear
      arena), |Ψ|² terms on N and the Sp(16) moment map;
    - *sign*: fermion-induced functionals prefer the spread unless there is a ghost (`thm:lock`; split or product
      regularisations escape it, and the sign is then the regulator's choice), and D-terms prefer the polystable
      orbit. Bosonic loops lean the right way only in the mass-independent reading, by about 0.1 b;
    - *rigidity and depth*: among the structures tested, the right-signed one, attractive adjoint exchange, has been
      declared in every instance. Strict K2 leaves no supersymmetric or asymptotically free rigidity. In the one
      known-physics candidate, odd-level heterotic strings, the supersymmetric-parent subclass at (5;5,5) is closed at
      tree level, with D5 anti-selected at one loop in the generic case (argued, not computed); the class as a whole
      is reduced to model building. In the uniform exchange class, at tree level, a mass-tuned light top doublet is at
      least as deep as D5.
  - **What stays:** the kinematic answer and its papers; the declared inputs; and, for a framework not yet named,
    `SPEC.md` together with N1–N8 as corrected (§9.2; N1–N8 come from an unrefereed note), as its entry test. The door
    counts are unchanged.
  - **What stays open** (§9.3; nothing in it has a result that lowers the input count, and the untested doors are
    unrated): doors H4, H7, H10 and H17; the OPEN-GENERIC and MODEL-BUILDING doors; the audit's six untested gaps; the
    loop's open seams (O1, O3, O5 and O17 have a computation attached); the residues of the 28 Oct notes; the su(16)
    race. *31 Oct: H17's tested readings are now CLOSED (tested), so the untested doors are H4, H7 and H10 (see "The untested spectral-action corners").* *2 Nov: four of the audit's six gaps (1, 2, 3, 6) are closed by `spectral_route_2026-09/notes/oa_gap_sweep_2026-11-02/REPORT.txt` (refereed; none lowers the input count); gap 4 is Test SPS-F; gap 5 stays open.* *3 Nov: gap 5 closed too (GAP5-DEAD, `spectral_route_2026-09/notes/gap5_twisted_g3221_2026-11-03/REPORT.txt`).* *3 Nov: gap 4 done at fixed order (SPS-F-DEAD with residue), so all six of the audit's gaps are closed.* *3 Nov: doors H4 and H7 are graded (`spectral_route_2026-09/notes/doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice; neither lowers the input count). H4 is CLOSED (data), given 𝒦. H7 splits in two. Its uses in the record (PS on the metric's fibre; Coleman–Mandula against internal–spacetime identifications) are CLOSED (theorem), given 𝒦: in a theory with the gauge structures the record considers with 𝒦, a compact group acting on the graviton's fibre acts trivially, with a vector frame or a scalar time function too (Lemma G), and with H0b and H2 the same holds for any dynamics (Lemma F). The PS-charged spin-two content it would admit is MODEL-BUILDING: σ's Fierz–Pauli branch CLOSED (tested, for constant classical vevs), towers MODEL-BUILDING, higher-derivative a ghost given H0a (its fakeon branch untested, bounded at MODEL-BUILDING), non-local the creative round's Konstein–Vasiliev candidate, MODEL-BUILDING / CLOSED as a source of numbers. The one untested door left is H10, rated low prior.* *9 Nov: H10 is CLOSED (theorem) for the vacuum bit η
    (`spectral_route_2026-09/notes/h10_scoping_2026-11-09/NOTE.md`, refereed once; applied to the blueprint's door
    table, which has no UNTESTED row left). 10 Nov: SPS-F's large-N_F branch is CLOSED (literature), the fixed point
    disfavoured, not refuted. The 2–3 Nov items are gathered in the entry "The obstruction audit's gaps, doors H4
    and H7, and the heterotic levels" under "Since 2 November".* *3 Nov: the heterotic gate's residue "level sets beyond k4 ≤ 5" is tested too (Test HG-L, `spectral_route_2026-09/notes/heterotic_higher_levels_2026-11-03/REPORT.txt`; refereed, accept with corrections, all applied): HGL-DEAD. At every left–right-symmetric strict-K2 level set where the channels that would select D5 at tree level are allowed, the gauge couplings do not match at weak coupling while the Pati–Salam currents are present at the string scale. The free-field constructions that could form those currents only below the string scale fail c ≤ 22. So the level corner of the string route for input (i) is closed; only unbuilt (interacting) constructions remain.*
  - **Still the author's:** the audit's three questions (above), and whether option (a) for the vacuum is final (the
    open decision under "The record to 27 September"). The restatement edits that the lemma proposes, for
    `rem:lockscope` and open problem (a), are not applied. §9.4 lists the record lines this turn did apply, and §9.5
    the referee's dispositions.
- **The SO(10) line (29 Oct; closed 30 Oct, the author's decision).** After the closure the author asked whether
  the soldered SO(10) (`spectral_route_2026-09/notes/soldering_2026-10/NOTE.md`) could be the separate structure
  that sets the vacuum bit, or one that gives numbers, and asked for proton decay to be rechecked. Four notes in
  `spectral_route_2026-09/notes/`, each refereed with every item applied, answer no for the constructions tested.
  - `so10_sign_check_2026-10-29/NOTE.md`, Test SO10S (frozen; protocol
    `spectral_route_2026-09/RESULTS_2026-10-29_testSO10S_carrier_sign.md`): **FREE**. With renormalisable
    polynomial Φ couplings and tree-level matching, SO(10) invariance at M₅₄ fixes the form of η_eff up to
    O(M₅₄/Λ): at the spinor-square identification it is λ₁₀₅₀ − λ₂₇₇₂ plus a free 54-threshold term. It does not
    fix its sign. With sign Φ insertions, which the soldered completion admits, SO(10) fixes nothing beyond PS × D.
    It also finds ITER_05's "F1 is the SO(10) Clebsch structure" false for the 210 (dated note there).
  - `proton_decay_audit_2026-10-29/NOTE.md`: the record's numerics reproduce, but the 7 Oct rate formula lacked a
    Fierz factor 2, so the bound on M_U is 5.1–6.5 × 10¹⁵ GeV (dated notes under "Fourteen directions" above and
    in the fourteen-directions note's §B2). The exclusion stands for the constructions tested. A soldered SO(10)
    realised non-linearly, with sign Φ in its gauge kinetic terms, predicts neither M_U nor τ_p.
  - `soldering_numbers_scoping_2026-10-29/NOTE.md`: no route found produces a number. The soldering supplies no
    scale. The one value it singles out, c′ = 0 under a transport premise, returns the excluded matching. Total
    asymptotic freedom in the SO(10) phase has no real one-loop fixed flow: it needs b₀ ≤ −2.19, and the soldered
    content has 34/3.
  - `creative_round_so10_2026-10-29/NOTE.md`: thirteen ideas for rigidity without supersymmetry, with SO(10) in
    mind, among them the author's (the signature transition, contours, a containing structure). None sets the bit.
    New: the bit's dimension-two channel, the 770 coupling g₄ that splits the sextet from the decuplets, outweighs
    the quartic channel for a light carrier, and SO(10) gauge loops from universal data above about 1.6 M_X give it
    the anti-D5 sign in every scheme. So Test SO10S's post-hoc "a universal UV quartic plus gauge running would
    give D5" holds in the quartic channel only (cross-noted there). The one sign-fixed D5 lever found, a declared
    complex 1728 near M̄_Pl, is MODEL-BUILDING, and no shortlist item can lower the input count.
  - **The target.** A dated note at H13 in `spectral_route_2026-09/notes/vacuum_bit_loop_2026-10/TARGET.md` says
    what a source of the bit would now have to fix, and its "Not a source" line is qualified. The 29 Oct closure
    and its reasons stand.
  - **Not applied** (the author's call): the scoping note's lines for the soldering note's §6 L2 and §5 and for N8
    (the blueprint's §9.2), and the round's line for the framework-design note's §8.4. Two of the four notes cite
    other sessions' uncommitted screens (joint emergence, κ group theory, positivity), labelled as such. *14 Nov: those
    three screens were committed on 4 Nov (11c6035); see "Three 29 Oct screens" at the end of this block.*
- **The spectral-action audit (30 Oct; corrections applied 30–31 Oct, the author's "record and correct").** The
  author asked for an audit of everything that uses the spectral action ("it's possible we made a mistake
  somewhere"). Six independent auditors re-derived their parts with their own scripts and controls, and two
  verifiers tried to refute every finding (`spectral_route_2026-09/notes/spectral_action_audit_2026-10-30/NOTE.md`).
  - **No error changes a conclusion, a verdict or a grade.** Schur convexity and `thm:lock` were re-derived two ways,
    with no counterexample in 1,200 comparisons. The finite triple, the a₄ traces, C = 12 and the boundary relations
    match CCM and CCvS. The RG engines match an independent three-loop benchmark. The Lorentzian repair leaves what
    the spectral action sees unchanged, and the one-loop vacuum tests use the spectral kinetic coefficient 2c₄.
  - **Seven local errors.**
    - `pt_engine.py` reads the couplings at the fixed scale 172.57 GeV, not at μ = M_t: Test A gives 181.3 GeV (was
      181.7), C.1 176.7 (176.9), the finite-Higgs hybrid about 185.6 (186.2), LR.3 about 181.8 and J.4 about 181.7.
      Test M, T4 and Q are self-consistent and unaffected; every verdict stands.
    - Reading A's "strictly decreasing" proposition lacks "for a positive cutoff, below the cutoff".
    - The 28 Sep declared-input file's Σ(M_N/M_WR)² is 8 in the spectral single-carrier normalisation, not 16.
    - Three frozen phase I–II papers: A2 (a factor 2 in Newton's constant; m_A = 1.14 × 10¹⁸ GeV), H (mixed
      normalisations; n = 0.524) and D (the F₂ moment, and truncation-minimum verdicts). Each conclusion survives.
  - **Scope and conventions.** The lock, and Schur convexity read on the Majorana block, hold with the bidoublet off
    (φ = 0); with it on, a positive cutoff can prefer rank one by an amount ∝ (|φ|/m_R)², negligible at the physical
    hierarchy. The shape masses quoted as "canonically normalised" are in the units of K = ½Tr(D_μD)²: divide by 2c₄.
  - **Applied** (the note's §4), and checked by two referees whose fixes are in: the restatement and its submission
    copy; the three split papers (`SPLIT.md` §13, rebuilt and refrozen); this file, PAPERS.md, the packs and the two
    READMEs; errata appended to eleven frozen RESULTS and dated files; 26 dated notes in 17 note files. Reading A
    stays unchanged, as the archive plan keeps it, and so do the hash-pinned frozen papers, Test S's pinned Hessian
    file and the two DIP protocol drafts; their errata are the note's §7 and the DIP erratum.
- **The untested spectral-action corners (31 Oct; the author's "lets try the things we havent tested yet").**
  After the 30 Oct survey of spectral-action reformulations, the five corners the record had left untested were
  pre-registered (frozen protocols in `spectral_route_2026-09/notes/untested_corners_2026-10-31/`, with the
  synthesis `NOTE.md`), run by the main session and four agents, and checked by three referees. All five close for
  the constructions tested, apart from PSG's wider MODEL-BUILDING class and two objects the literature leaves
  undefined (JOR; TWR's ρ-adjoint action). None lowers the input count.
  - **H17, finite Dirac ensembles (Test DE).** No weight or coupling tested puts any weight near rank one, and
    averaging over extra geometries with a convex cutoff keeps the spread. As registered INCONCLUSIVE (one check
    was mis-designed); with a stated deviation, CLOSED (theorem + tested). Repulsion makes the spectrum less equal
    and suppresses rank one: the record's [S] was half right.
  - **Functionals built from the PS generators (Test PSG).** The gauge sector's own trace gives η > 0 only for a
    positive weight and the Li sign only below −7/54, while healthy gauge kinetic terms need more than −1/22, for
    the cutoffs tested: CLOSED (tested), the vector-supertrace lock. Quadratic members are Li-blind (theorem); the
    wider class selects D5 only through declared quartic combinations (MODEL-BUILDING).
  - **Per-sector cutoffs (Test PSC).** None of 1396 route-B2 pairs is healthy at D5: CLOSED (tested). Two new
    theorems, for one family, φ = 0 and flat ℝ⁴: the Majorana kinetic lock (a rank-one preference forces the
    Majorana field's own form factor negative below 2m_R) and the partner lock (at a stationary D5 the 56 partners
    have a negative Euclidean kernel below 2m_R for every admissible cutoff, whatever holds the radius, when the
    trace that induces the Majorana kinetic term carries all the H-dependence apart from functions of tr HH†; a
    declared extra H-dependent term escapes it).
  - **A relaxed twisted phase (Test TWR).** From the D5 seed the twisted fluctuations reach the composite cone,
    where the action still prefers the spread; the ρ-adjoint action is not defined: CLOSED (tested), with that
    action NOT-DEFINED. This answers the first half of VACUUM_PRIORITIES_2026-09-21.md l.153's open item for the
    grading twist; its "justified grand representation" half stays with ASA L6's inference.
  - **Jordan geometry (Test JOR).** Boyle–Farnsworth define no condition on D, no fluctuations and no action:
    NOT-DEFINED; under the natural completion, CLOSED (tested).
  - **Applied** (the note's §6, with the record-turn referee's fixes): the blueprint's H17 row (to CLOSED (tested),
    for the finite-ensemble and averaged-geometry readings) and H14′ row (to CLOSED (theorem)), with its counts
    (closed 17, MODEL-BUILDING 8, OPEN-GENERIC 4, UNTESTED 3); dated notes in the blueprint, the non-additive
    scoping, the indefinite-trace lemma (with a relabelling of its rc1 example: the intended pair gives 3.3800 and
    0.8450), the audit note and the 22 Sep P1 and A3 files; this file and the two packs. Beyond the note's list,
    dated notes record the same regrades in the lemma's §3.1, the vacuum-bit loop's CLOSED.md and the last-round,
    obstruction-audit and premise-audit notes. VACUUM_PRIORITIES_2026-09-21.md stays unchanged (its hash is
    recorded and the archive plan lists it), and so does the restatement (the author's call).
- **The module choice (1 Nov; Test MC, from the author's "keep searching for results that reduce the number of
  inputs").** The restatement took the Chamseddine–Connes module K_F as "an additional module choice" (RS proof of
  thm:reconstruction and Conclusion), because the Cartan paper's carrier is not unitarily equivalent to it and is
  Yukawa-sterile. Test MC (`spectral_route_2026-09/notes/module_choice_2026-11-01/`: frozen PROTOCOL, REPORT,
  referee 1 MUST / 5 SHOULD / 8 MINOR, all applied) asked whether the choice is forced.
  - **Verdict MC-UNIQUE.** On S there are exactly two J-odd support splits commuting with the compact spin ideals
    and, up to sign, two gradings commuting with A_PS (γ_F and χ_+). All four combinations give the same algebra
    steps (A_PS, then A_SM); only (colour-chirality halves, γ_F), which is K_F, admits a quark Yukawa coupling. Among
    all faithful 32-dimensional KO-six A_PS-modules (22 classes) K_F is again the only one, with a proof by the
    endpoint rule. On the Cartan bimodule no first-order operator joins a quark doublet to a quark singlet, under
    any grading.
  - **Reading.** The module is selected by the observed fact that quarks are massive, and is already implied by
    input (vi); the input list does not change, and nothing is derived. It rests on three premises already in the
    record: a vacuum (fluctuation vevs included) that is first order for A_SM; the same split in every family; and a
    grading commuting with A_PS (if dropped, anomaly freedom fixes it). A lepton Yukawa does not select (14 of 22).
  - **Side findings.** The Cartan paper's grading Γ = χ_+, read as a physical chirality, is anomalous (su(4)³ = 4);
    the restatement's γ_F is not. On K_F, for one family, the first-order Dirac operators form a real space of
    dimension 32 (the Yukawa maps, 16, and a Majorana family of the Cartan paper's shape, 16).
  - **Applied** (REPORT sec. 8): RS, in both copies (`restatement.tex` and `submission_draft_2026-10-22/`): the
    proof of thm:reconstruction, new Remark rem:carrier (4.3), the Conclusion, a sentence after the Krein-form
    sentence, check A32 and the bibliography entry TestMC. The Cartan paper: new Proposition 7.9
    (prop:quark-selection, proved in the paper) and Remark 7.10, with the abstract, the Section 7 introduction,
    Proposition 7.7, Remark 7.8, Theorem 9.1(iv), the limitations and the external-results appendix (27 → 29 pp;
    the numbers that other papers cite are unchanged; the Zenodo package is not rebuilt). fg: one sentence in
    sec3_triple citing Proposition 7.9. PAPERS.md and the two packs.
- **Carrier nondegeneracy (1 Nov, later; Test CN).** The premise "with carrier nondegeneracy" of RS thm:reconstruction
  (D4 of the Cartan paper) selects the 40-dimensional A_PS among the eight order-zero assignments. Test CN asked
  whether it is an input (`spectral_route_2026-09/notes/carrier_nondegeneracy_2026-11-01/`: frozen PROTOCOL with
  Amendment A1, REPORT, referee 2 MUST / 3 SHOULD / 8 MINOR, all applied).
  - **Registered CN-ERROR; under A1, CN-REPLACED-F.** Control C4 failed: on the Cartan split, trace unimodularity
    keeps fermion number, i chi_+, in the gauge algebra. A1, written before any result was read, decides gauge
    consistency on derived algebras; it is a weakening that changes no test-set entry.
  - **Tier O (masses).** Of the twelve degenerate graded classes, exactly one admits a quark Yukawa with a grading
    that is anomaly-free under k: the colour-chirality split with A = M_8(C) + M_8(C) + R and +-gamma_F (one family;
    first-order vacuum). Its colour-invariant mass terms are K_F's, and D5 is vacuous on it. So masses alone do not
    replace nondegeneracy.
  - **Tier F (gauge content).** All twelve degenerate carriers gauge su(8) factors. The mass survivor leaves two
    colour SU(3)'s unbroken at the vacuum (one for up-type, one for down-type quarks) and is anomalous under its own
    gauge algebra.
  - **Reading.** In the record's framework (Reading A main.tex l.61-62, sec1_intro l.85-88; RS l.2587-2589),
    nondegeneracy is not independent: K1 and the observed single colour force remove it. With unimodularity, K1 also
    fixes the support split (the Cartan split would gauge anomalous fermion number), agreeing with Test MC. It
    would be a premise again only if the gauge group were declared Pati-Salam independently of the algebra.
  - **Applied:** RS (both copies): a third paragraph in rem:carrier, the fermion-number qualifier in App. A, check
    A33 and the bibliography entry TestCN. The Cartan paper: Remark 4.7 (rem:nondeg-scope) gains the derived unitary
    Lie algebras of the eight assignments, plus a pointer from the limitations. PAPERS.md and the two packs.
- **Housekeeping.** Git now ignores the `*_checkpoint.jsonl` run checkpoints (`.gitignore`). They
  duplicate the run JSONs and were never committed.

*Added 14 Nov: four entries for 25–31 Oct work that was not entered at the time.*

- **How special the kinematic match is: the specialness audit and the naturality characterisation (25–30 Oct;
  refereed).** The author asked whether one family with the right quantum numbers is special, since SO(10) models
  also give it (`spectral_route_2026-09/notes/specialness_audit_2026-10-25/NOTE.md`, scripts in `working/`; committed
  32de18d). Its §8 led to a second note on replacing irreducibility
  (`spectral_route_2026-09/notes/no_new_constants_2026-10-29/NOTE.md`; committed 0ae8fe7 and 14a4063).
  - **One fact, not several.** For any embedding of the SM algebra in a compact subalgebra, a (half-)spin module
    carries one chiral family without mirrors exactly when the internal space is 10-dimensional with signature (6,4),
    (4,6) or definite; the hypercharge is then fixed up to signs (checked for N ≤ 13; under the net-chirality reading,
    §8.2's lemma, for every N).
  - **Not unique to the metric fibre.** On a 4D Lorentzian base the Lorentz module Λ¹ ⊕ Λ² (so(1,4), so(2,3), the
    Poincaré algebra) gives the same fact for every invariant form. A rough look-elsewhere count makes the chance that
    some natural object of 4D gravity shows it of order one, so the fact carries no weight for the bundle against
    those competitors.
  - **What separates the fibre (corrected by the referee, M1).** Spacetime reflections act on Sym² with determinant
    −1 and on Λ¹ ⊕ Λ² and every 10-dimensional semisimple Lie algebra with +1. So only on the metric fibre are P and T
    compatible with one chiral family, as P-type left–right parity with PT trivial; on the gauge algebras only PT is,
    as the C-type map.
  - **Naturality (§8).** Given (N1) an irreducible natural vector bundle, (N2) net one family and (N3) the gauge-plane
    condition of thm:gauge (a), the bundle is Sym²T* or Sym²T up to a density weight and the orientation character,
    with the image of G₋½, signature (6,4) and P-type parity; the unimodular weights have no solution. λ stays
    "characterised, not derived". The second note finds that "no new constants" is only a uniqueness premise (its
    referee's M1) and replaces irreducibility by positivity on the physical quotients (N3b⁺) plus (N0), "the Lorentz
    group acts nontrivially on the internal space": (N0) removes the Lorentz-trivial bundles with a definite form, such as the
    trivial ℝ¹⁰ of ordinary SO(10).
    (N0) is a new premise, not derived; reading (ii) is covered at every order (§9, 30 Oct).
  - **Refereed:** the audit 3 MUST / 8 SHOULD / 12 MINOR and its §8 1 / 6 / 11; the second note in three passes
    (the first 1 / 6 / 8, the third 1 / 2 / 6); all items accepted. Kinematic only; no input moves.
  - **Not applied:** the proposed restatement wording (audit §7.3 and §8.5) and the second note's record lines (§6).
    The crux paper and BIG cite the audit.
- **Three 29 Oct screens: joint emergence, κ from group theory, positivity (exploratory, unrefereed; committed
  11c6035 on 4 Nov).** Each answers one form of the author's question about what a dynamics would need; all three are
  in `spectral_route_2026-09/notes/`. None lowers the input count.
  - `joint_emergence_scoping_2026-10-29/NOTE.md`: emergence of gravity alone cannot set the bit (blindness), so the
    screen asks for one substrate giving both the metric and the internal sector. No programme on its list passes
    both questions. Its one literature look, pregeometric spinor gravity, is MODEL-BUILDING (K-b: no paper read poses
    the orientation of an internal condensate). *13 Nov: the IKKT-type look it left unrun is CLOSED under strict K2
    (Check M, `notes/upstream_frameworks_check_2026-11-13/NOTE.md` §2, refereed once).*
  - `kappa_group_theory_2026-10-29/NOTE.md` (script and output beside it): group theory alone does not fix the
    adjoint-exchange data. κ = c/b must lie in about 1.01–1.063 and simple ratios fill that band densely; the sign of
    η_eff flips between natural coupling assignments (Casimir −1, inverse Casimir +1, dimension −17/5, inverse +3).
    CLOSED-BY-RECORD as a structural origin; the κ band and the η_eff sign stay declared.
  - `positivity_vacuum_scoping_2026-10-29/NOTE.md`: positivity and unitarity act on a theory, not on its vacua, and
    bound derivative operators or the size of quartics, not the sign of the non-derivative quartic. CLOSED on paper
    as a vacuum selector; a positivity-fixed sign of the derivative couplings that feed η_eff at one loop is
    MODEL-BUILDING at best. Its proposed move of the framework-design row 12 is not applied.
- **Test FPS: the soldering field's Fierz–Pauli branch, door H7 (29 Oct; frozen, run, refereed; committed 03e1371).**
  The one untested bundle-specific sub-door of H7: give σ a Fierz–Pauli kinetic term so that its PS-charged
  components become massive spin-two fields (protocol
  `spectral_route_2026-09/RESULTS_2026-10-29_testFPS_sigma_fierz_pauli_window.md`, results appended; note and scripts
  `spectral_route_2026-09/notes/h7_sigma_fp_2026-10-29/NOTE.md`).
  - **Verdict: sub-door CLOSED; residue MODEL-BUILDING.** Run 1 passed every control.
  - **The vacuum (exact, for constant classical vevs and δ_AB):** the FP term breaks the O(6,4) redundancy that kept
    PS unbroken; every Lorentz-invariant vacuum has rank ≤ 1 and cannot solder (SOLDERING-LOST).
  - **The window:** the branch's 10-plet (a colour triplet with Q = ∓⅓ and an electroweak bidoublet) loses tree
    unitarity at √s = 4.0–5.2 m for every mass from 1 TeV to 10¹⁷ GeV, against the pre-registered 10 m; so a tower
    or a declared completion is needed within a factor of about 5. The amplitudes follow Porrati–Rahman's scaling.
  - **Referee:** 0 MUST / 4 SHOULD / 19 MINOR, all accepted; verdict unchanged. After SOLDERING-LOST the signature is
    not bundle-only.
  - **Applied** (29 Oct, the author's request): dated notes at FD §8.4 and the blueprint's H7 lines. *3 Nov: door H7
    is then graded as a whole (`spectral_route_2026-09/notes/doors_h4_h7_scoping_2026-11-03/NOTE.md`; the entry
    "The obstruction audit's gaps, doors H4 and H7, and the heterotic levels" under "Since 2 November").*
- **Why every natural principle prefers the balanced vacuum (30–31 Oct; exploratory, the 31 Oct scopings refereed
  once; committed 2fc7f2e).** Six notes in `spectral_route_2026-09/notes/` asked whether a principle other than
  energy selects D5, and why the record keeps finding the opposite. None lowers the input count.
  - `classicality_screen_2026-10-30/NOTE.md` (unrefereed): no classicality principle selects. Maximal moment-map
    norm picks D5 but is circular as a selector and, as an energy, is the declared attractive exchange
    (MODEL-BUILDING); minimal invariant uncertainty picks the colour sextet, the anti-D5 side.
  - `auxiliary_moment_map_screen_2026-10-30/NOTE.md` (unrefereed): CLOSED. The non-compact generators of so(6,4) map
    the carrier into the other half-spinor, so the reversed-sign part of a Killing-weighted |μ|² vanishes on the
    whole carrier, whatever field carries it; what remains is the ordinary D-term sign (Kempf–Ness, anti-D5).
  - `fibre_boundary_scoping_2026-10-31/REPORT.txt`: CLOSED. The PS group is transitive on every boundary stratum of
    SO₀(6,4)/K, and the stratum the fibre singles out (the maximal isotropic planes, N_k among them) fixes one line,
    which is maximally entangled: the boundary picks E, not D5 (referee: verified).
  - `anti_selection_audit_2026-10-31/REPORT.txt` (`DISPOSITIONS.txt` takes precedence): grade PARTIAL. Theorem T, for
    the first-moment class: on the unit sphere of Sym²(C⁸), every strictly convex Ad-invariant function of the PS
    moment map is maximised exactly on D5's orbit, and the concave mirror puts D5 at the minimum. The report's
    "exceptions lemma" is false as stated (referee MUST): every right-signed case found is boson-signed, concave in a
    quantity D5 maximises; second-moment functionals are outside T. D5 is characterised, not selected.
    **Applied:** restatement Remark rem:momentpolytope (from `RS_REMARK_DRAFT.tex`; in 2fc7f2e).
  - The same `DISPOSITIONS.txt` covers the early-universe scoping (`early_universe_selection_2026-10-31/REPORT.txt`:
    no undeclared potential has D5 as a local minimum, so history can only choose among a declared potential's minima;
    the relaxation of η is MODEL-BUILDING).
  - `boson_channel_tests_2026-10-31/`: a six-condition screen for a bosonic sector (`CHANNEL_SCREEN.txt`, C1–C6;
    unrefereed) and three studies. `depth/REPORT.txt` (unrefereed): non-uniform adjoint exchange is TUNED, a region
    well below 1 % of a natural prior box. `fibre_modes/REPORT.txt` (unrefereed): the fibre's own modes FAIL at C3;
    only the majorant modulus (6,2,2) passes C1, and only in the (15,1,3) channel. `frontier_survey/REPORT.txt`
    (refereed once: 2 MUST / 7 SHOULD / 15 MINOR, all applied): no candidate of 19 passes R1–R5. Lemma FU: with
    every su(16) channel weighted by a non-increasing function of the PS Casimir, the window, the doublet ordering
    and the depth inequality cannot all hold. The best candidate, a flavour-universal hidden-sector exchange, needs
    one of two levers fixed by no principle (a suppressed χ₋ channel, or a (10,2,2) excess). Its test draft
    (`PREREG_DRAFT.txt`) is not frozen, not run and not recommended.
  - **Not applied:** the frontier survey's §8 corrections (to `FRONTIER_PROMPT.txt`, `depth/REPORT.txt`,
    `CHANNEL_SCREEN.txt`, the su(16) note and the blueprint's §9.1 item 2; see section 5 below).

### The record to 27 September

The 22–23 Sep notes cited below (`SYNTHESIS.md`, the two addenda
`ADDENDUM_2026-09-23_other_side.md` and `ADDENDUM_2026-09-23b_D5.md`, and the
panel reports under `working/`) all live in
`spectral_route_2026-09/notes/missing_ingredients_2026-09-22/`. The 25 Sep
topology review is `spectral_route_2026-09/notes/topology_2026-09-25/`
(`TOPOLOGY_AND_BEYOND.md`, cited below as "the topology review"; exploratory,
not pre-registered). The 25 Sep dynamics diagnosis is
`spectral_route_2026-09/notes/dynamics_diagnosis_2026-09-25/DIAGNOSIS.md`
("the diagnosis"; also not pre-registered). Its tests, set out in
`spectral_route_2026-09/FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md`, were
run the same day as frozen protocols (T1–T4; T5 not run). Their one-page
summary is `spectral_route_2026-09/SUMMARY_2026-09-25_dynamics_tests.md`. On
26 Sep a scoping review of the Lorentzian spectral action
(`spectral_route_2026-09/notes/lorentzian_spectral_action_2026-09-26/`) led
to one frozen protocol with two jobs,
`spectral_route_2026-09/RESULTS_2026-09-26_lorentzian_spectral_action.md`
("the Lorentzian jobs"): reading A's Lorentzian mass shell (Job 1) and the
lock in Lorentzian signature (Job 2). A second frozen protocol the same day,
`spectral_route_2026-09/RESULTS_2026-09-26_reading_A_lorentzian_repair.md`,
found the unique repair of Job 1's defect. Reading A
(`spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-26.md`) and the
restatement (`restatement_paper/README.md`) were revised to carry it. On
26–27 Sep a review of S. Austermann's Gauss-equation dynamics
(`spectral_route_2026-09/notes/austermann_gauss_2026-09-26/README.md`; his
papers are in `literature/austermann_2026/`) led to one frozen protocol,
`spectral_route_2026-09/RESULTS_2026-09-27_sigma2_gauss_lead.md` ("the σ₂
test"). Later on 27 Sep three frozen protocols tested the remaining sources
of dynamics:
`spectral_route_2026-09/RESULTS_2026-09-27_physical_hierarchy_hessian.md`
("the Hessian test"),
`spectral_route_2026-09/RESULTS_2026-09-27_planck_boundary_map.md` ("the
(k_tr, n) map") and
`spectral_route_2026-09/RESULTS_2026-09-27_cm_enlarged_tangent_group.md`
("the CM test"). In the afternoon of 27 Sep five more frozen protocols took
up the missing force fields ("the KK line"):
`spectral_route_2026-09/RESULTS_2026-09-27_null_direction_kk.md` ("the KK
test"), `…_flux_stabilisation.md` ("the flux test"),
`…_hybrid_kk_finite.md` ("the hybrid test"), `…_kk_thresholds.md` ("the
threshold test") and `…_finite_higgs_hybrid.md` ("the finite-Higgs test").
Two exploratory workflows followed, both not pre-registered: a brainstorm of
Majorana-triplet mechanisms (`spectral_route_2026-09/notes/majorana_mechanisms_2026-09-27/`,
"the Majorana brainstorm") and a search for repairs of the KK mechanism
(`spectral_route_2026-09/notes/kk_repair_2026-09-27/`, "the KK repair search").
Each proposed one decisive check, and both were run on 27–28 Sep as frozen
protocols: `spectral_route_2026-09/RESULTS_2026-09-27_testLD_covariant_majorana.md`
("Test LD") and `spectral_route_2026-09/RESULTS_2026-09-27_flux_vacuum_stability.md`
("Test FVS"). Their derivation stage is in
`spectral_route_2026-09/notes/ld_fvs_derivations_2026-09-27/`.

**What is established (conditional on declared inputs).**
- The DeWitt fibre has inertia (6,4) and curvature R_F = −9. Its compact
  algebra is of Pati–Salam type and the chiral content is a 16 (phases I–II,
  corrected 7 Sep).
- Observer polarisation, which Euclideanises the fibre, has Pati–Salam
  stabiliser only at the DeWitt parameter value λ_DeWitt = −1/2. The
  uniqueness is a local theorem. Since 22 Sep it is read as a statement about
  the gravitational contour, not about the internal vacuum (`SYNTHESIS.md`
  §0 item 4; `working/P3_structure.md` headline 3).
  - *Banner, 16 Oct.* The rigidity theorem stands for ultralocal data (the
    trace flip; Q4's class). Its physical reading, that the Euclideanisation
    of the quadratic action is the observer polarisation, so that convergence
    forces the Cartan datum, does not survive gauge-covariant contours: the
    per-wave (Liu–Marolf–Santos) contour polarises only the physical quotient,
    and no completion of it to the fibre is an observer polarisation
    (`spectral_route_2026-09/notes/covariant_contours_2026-10-15/NOTE.md` §0
    item 3, theorem CC05.e; refereed). What an observer still supplies is a
    time direction at spacelike momenta. The 18 Sep result file
    (`spectral_route_2026-09/RESULTS_2026-09-18_euclideanisation_uniqueness.md`)
    carries the same banner.
- Under "reading A" (J₊, χ₋) of the almost-commutative framework, the fibre's
  Clifford data reconstruct the Chamseddine–Connes–van Suijlekom Pati–Salam
  finite geometry. A framed observer supplies the complex structure whose
  stabiliser is the Standard Model group. In the separated reading, the only
  one left (see below), the observer and the framed observer are gauge labels
  of the internal condensate, not suppliers of dynamics, and the kinematic
  core is a type-matching selection rule that needs only λ_DeWitt < −1/4
  (`SYNTHESIS.md` §0 item 4, §2.4).
  - **Caveat (26 Sep, Job 1 of the Lorentzian jobs: TACHYONIC-ν).** Taken
    literally in Lorentzian signature, reading A's product
    D = D_M ⊗ 1 + χ_M ⊗ D_L, with the adopted Grassmann J-bilinear, gives
    exactly physical quarks and charged leptons, but every neutrino shell is
    non-real (tachyonic for M_R > 2m_D, a complex pair below).
  - The cause is structural: the ν_R Majorana block commutes with χ₋ while
    the Dirac blocks anticommute with it.
  - None of the four alternative encodings tested keeps the axioms, healthy
    shells and the Majorana term together.
  - The Euclidean formulation (D_E = χ₋D_L) is unaffected.
  - **Repaired the same day** (frozen protocol
    `spectral_route_2026-09/RESULTS_2026-09-26_reading_A_lorentzian_repair.md`:
    UNIQUE REPAIR, REPAIR HEALTHY).
    - Change the finite real structure and Krein form from (J₊, χ₋) to
      (J₋, γ_F), keep the paper's product rule, and use D_F = χ₊D_L
      (equivalent to Barrett's iD_E).
    - Every shell is then physical, with the Euclidean masses and seesaw.
    - It brings Majorana–Weyl spinors (J² = +1), a kinetic metric definite on
      all states, and the Clifford-compatible J.
    - The algebra, order-one equalizers and fluctuations are unchanged.
    - Among the eight candidate data it is the only one with all four
      properties.
    - Cost: the total Krein form is not uniform over Cl(7,7), and D_F's
      bidoublet is χ₊Γ(v) (Γ(v) on particles).
    - Reading A carries it since its 26 Sep revision (`thm:shells`,
      `thm:repair`; `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-26.md`).
      The restatement carries it too since its 26 Sep revision
      (Proposition 6.1, `prop:lorentzian`).
- The correlated fluctuation image of the finite Dirac operator is confirmed:
  20 real coordinates for the special seed (independently re-derived), and 40
  for the general seed (confirmed in structure, not re-run).
- The spectral boundary relations for this representation are derived:
  g₄ = g_L = g_R, g² = π²/(2f₀), λ = 8g²ρ (here λ is the scalar quartic, not
  the DeWitt parameter), y_M² = 8g², y² = g²/2 (three-family values, one dominant family; 30 Oct audit), and at the cutoff η = −4α.
- **One wall** (`SYNTHESIS.md` §2.1). The dynamical walls of phases II–IV are
  one fact. A positive single-trace functional Tr F(D†D) with F convex is
  Schur-convex in the spectrum, so on the composite cone the
  Standard-Model-preserving rank-one Majorana spectrum is the fixed-norm
  *maximum*. This covers the 10 Sep rank-two preference,
  `VACUUM_PRIORITIES_2026-09-21.md` Prop. 2, η = −4α at the cutoff, the Krein
  sector and Stage H. The same fact had been proved three times (10, 21 and
  22 Sep) without cross-reference.
- **The lock theorem** (`working/P4_referee.md` R1-12). Take flat space,
  constant finite fields with the bidoublet off (φ = 0), one family (30 Oct audit), one Dirac-type sector, the gauge
  form factor at
  quadratic order, and Euclidean signature. Then
  for every admissible cutoff function F (f in the papers; 30 Oct audit), the energy of rank one minus that of any
  equal-norm spread is an integral, with a non-negative weight μ, of the gauge
  vacuum-polarisation form factor π(q) = 4∫₀¹ ξ(1−ξ) F(ξ(1−ξ)q) dξ.
  - So the spectral action can prefer the SM vacuum at total scale
    M = (m_R/Λ)² only if π < 0 somewhere at p² ≤ 4MΛ², i.e. only with a gauge
    ghost below about 2m_R.
  - An independent spot-check found no counterexample: 16 of 40 random
    cutoffs prefer rank one (34 of the 40 change sign, the 16 among them; 30 Oct audit), and all 16 have π < 0 in that
    window (`working/orch_lock_check.py`; log
    `spectral_route_2026-09/results/missing_ingredients_orch_lock_check_run1_output.txt`).
  - On 24 Sep it was extended to curved and compact backgrounds: a theorem
    for completely monotone cutoffs on any background, and a scan for other
    healthy cutoffs, which flip only at the cutoff scale
    (`spectral_route_2026-09/RESULTS_2026-09-24_predictive_tests.md`, test B).
    The theorem needs the gauge background to act trivially on the
    right-handed slots (gravity and SU(2)_L qualify).
  - On 25 Sep the topology review extended it to every flat-connection
    background: any fundamental group, abelian or not, the broken SU(4),
    SU(2)_R and B−L holonomies included, and either spin structure. For
    completely monotone cutoffs the spectral action is a positively weighted
    sum of single traces, one per holonomy class, and the lock holds class by
    class (the "class-weighted lock"; topology review §2).
    - The independent check T1 (25 Sep) confirms this for a *parallel*
      finite Dirac operator.
    - It corrects the review's first step: "commutes with the holonomy" does
      not follow from [A_μ, D_F] = 0.
  - Still open: non-flat broken-direction backgrounds (fluxes, instantons)
    beyond quadratic order.
  - **Lorentzian signature: the lock holds** for the Feynman spectral action
    of the one-sided Dang–Wrochna cutoff class, in every healthy encoding
    (26 Sep).
    - Job 2 of the Lorentzian jobs was formally INCONCLUSIVE. Its only failure
      was a finite-difference sub-check whose tolerance the method could not
      reach.
    - The frozen rerun `spectral_route_2026-09/RESULTS_2026-09-26_lorentzian_lock_rerun.md`
      replaced that sub-check with an analytic derivative check (3 × 10⁻⁸)
      and drew a fresh seed. It reproduced Job 2 bit for bit and gave
      **LOCK HOLDS**, with 0 counterexamples in 90 000 rank-one-preferred
      cases, as Job 2 found.
    - The only loophole lives in the literal Krein square, the operator whose
      neutrinos Job 1 finds tachyonic. It is empty at the physical hierarchy.
- **The fix is a sign, not a functional** (`SYNTHESIS.md` §2.2). The SM
  direction needs a negative purity-type single-trace coefficient held up by a
  dominant positive double trace. This is the regime of Li (PRD 9 (1974) 1723);
  Karimi Khozani (arXiv:1905.04533) states the same window for spectral
  Pati–Salam.
  - A double trace alone gives η = 0 on the cone. The shapes (α, η, κ) are
    (1, −4, 4) for the single trace, (1, 0, 0) for the double trace and
    (1, −2, 0) for a colour or weak partial trace.
  - The paper's own section 9 EFT (`eq:positive-potential`,
    `thm:eft-vacuum`) already has these signs.
  - *Note added 21 Oct.* The one-sign compression (`SYNTHESIS.md`'s Q9)
    flips the doublet ordering together with the shape because it acts on
    the whole finite trace. The record's working realisation of the flipped
    sign, the declared su(8)-current exchange, acts on the right-handed
    block only. There the doublet ordering at D5 does not flip inside the
    window; with the exchange on the whole right-handed density it flips
    at κ = 2, outside the window. So in that realisation the Majorana
    orientation and the doublet splitting are two signs
    (`spectral_route_2026-09/notes/vacuum_gw_fulldensity_2026-10/NOTE.md`
    §2, §6).
    *Later on 21 Oct:* on the whole Weyl density (the su(16) exchange,
    whose quartic is Q9's functional up to scale) the ordering does flip
    with the shape at κ = 1, as Q9 says, through the exchange's L–R
    block (healthy only with compact kinetic terms). But at tree level,
    with masses tuned to make the up-type doublet light at D5, that
    doublet's own vacuum is deeper than D5 in the whole window. So in
    every realisation the record has computed, (ii) stays an independent
    requirement
    (`spectral_route_2026-09/notes/vacuum_su16_exchange_2026-10/NOTE.md`
    §5).
- **The vacuum datum is D5, and it is one bit** (`ADDENDUM_2026-09-23b_D5.md`).
  The Majorana-shape input is the maximality premise D5 of the KO-6 (Cartan)
  paper (`spectral_algebra_paper/y14_cartan_spin_finite_algebra.tex`,
  thm:variational). It is the same datum as CCM's Prop. 2.11 with Def. 2.20
  and the massless-photon condition [D, C_F] = 0 (hep-th/0610241, Remark
  2.19), as CCvS's order-one-restoring vacuum (arXiv:1304.8050), and as the
  purity of the pure spinor.
  - This identification is not new: CCvS, CCM and Reading A's `sec:vacuum`
    already make it. What is new is bookkeeping: the programme's dynamical
    "Majorana-shape sign" and D5 are one datum, and the spectral action
    answers it the wrong way (the lock theorem).
  - No physical principle examined derives D5 (see below). The one reduction
    that holds: the KO-6 paper's rank-one activation hypothesis, made
    technically natural, implies D5. So the whole Majorana vacuum datum is one
    bit: "each family has exactly one superheavy right-handed Weyl state, and
    this is technically natural".
  - The CCvS tension is settled as a difference of regime (27 Sep, the
    Hessian test). CCvS claim the SM vev is a local minimum at hand-picked
    Yukawas with v ~ w, where the Dirac block breaks U(8) at full strength.
    - On the corpus's general-seed fluctuation space their point is exactly
      marginal: the six Majorana shape eigenvalues are 0, and the leptons are
      massless. The full 40-dimensional Hessian there also has a tachyonic Σ
      direction, so "local minimum" holds only for the Δ block.
    - The shape mass is m² = −2c₂ + 4c₄(m(e_R)² + m(u_R)²), in the units of K (physical m² = value/2c₄; 30 Oct
      audit). It is
      non-negative only once the Dirac masses reach the Majorana scale.
    - At the physical hierarchy (m_D/M_R ~ 10⁻¹²) the six shape directions
      are tachyons at −2c₂(1 − O(10⁻²³)): the SM vacuum is a saddle.
- **Topology projects the vacuum arena; it does not select a vacuum**
  (topology review §3, scripts in its `working/`).
  - Up to conjugation and the centre, exactly one holonomy (of any order)
    keeps SU(3)×SU(2)_L and a Higgs zero mode and leaves only leptonic
    components of the (4,1,2) precursor X. It is W_B = exp(2πi(B−L)) =
    exp(4πiY) = diag(ω,ω,ω,1) ⊗ 1 ⊗ 1, the order-3 centre element of the SM
    group (the monolith's class B-I-I).
  - On the cone it makes the SM orbit the only zero-mode vacuum orbit, and it
    removes the colour-triplet leptoquark and the sextet.
  - No holonomy or flux (any π₁) separates ν_Rν_R from ν_Re_R and e_Re_R
    while keeping the Higgs and SU(2)_L: the charge bit of D5 survives on the
    linear arena.
  - Field-theory orbifolds S¹/(Z2×Z2′) with free intrinsic parities can also
    split the doublets; their two parities are Ad(J₊) and Ad(J₋). The
    spectral-triple implementation U = uJuJ⁻¹ fixes those parities and then
    removes the Higgs for every SU(2)_R parity. The canonical survivor is the
    cone plus W_B.
  - No automorphism of Pati–Salam fixes Y without fixing B−L and T3R, so the
    last rank step always needs the condensate (or a Stueckelberg mass).
- **Declared extensions tested on 24 Sep** (committed eee657c).
  - J, a heavy adjoint carrier: MODEL-BUILDING at both locks, qualified by
    CONE-NO-GO. Tree exchange of a (1,1,3) triplet aligns the Majorana
    condensate sign-free; the (15,1,1) alone never does; the adjoint is not in
    the menu (`spectral_route_2026-09/RESULTS_2026-09-24_adjoint_parity_tests.md`).
  - LR, left–right parity: CONSISTENT. The fibre's Pin parity maps both menus
    onto themselves, the one-sided vacuum is generic, and m_R = 4.52 × 10¹³ GeV
    follows from SM data.
  - G, the gravitational contour: CONDITIONAL. The Euclidean-first and the
    causal definitions give opposite weights, and the construction decides
    neither.
  - U, a state principle for the vacuum: REFORMULATION. It forces D5, a common
    family line and a discrete residue, but nothing supplies J
    (`spectral_route_2026-09/RESULTS_2026-09-24_qg_structure_tests.md`).
- **Gauge fields from the null-direction space, kinematically** (27 Sep, the
  KK line).
  - The null cone of the DeWitt form on ℝ^{6,4}, cut by the observer's
    majorant, has unit section S⁵ × S³. Its quotient N = (S⁵ × S³)/ℤ₂ has
    isometry group Pati–Salam, so Kaluza–Klein reduction on N gives the
    Pati–Salam gauge fields as components of a 12D metric, with a neutral
    graviton and g_L = g_R automatic. It is the first construction in the
    programme with geometric force fields that does not charge the graviton.
  - With the flux vacuum's covariant flux counted (the threshold test's
    "flux doubling"), g₄² = 6/(M̄_Pl a)² and g_L² = 4/(M̄_Pl b)² for S⁵ and
    S³ radii a and b.
    - Equal radii are excluded (the KK test: 3/2 against 0.85), and the
      Einstein product is inconclusive.
    - The data need a/b = 1.327, with 1/a = 4.8 × 10¹⁷ GeV and
      1/b = 6.4 × 10¹⁷ GeV. 1/b lies just above the (k_tr, n) window, so
      "KK scale = k_tr" is weakened.
  - The family cannot come from the KK tower. N's Dirac index vanishes
    (Witten's obstruction), so every KK fermion is vectorlike in 4D (the flux
    test). This corrects the KK test's "one chiral 16", which is a 16 of
    Spin(10) that is 16 ⊕ 16̄ in 4D.
  - The hybrid test takes the family from the finite space instead, as
    Killing spinors of N with no internal Dirac operator. The Kosmann
    derivative acts as the spin representation, the couplings are universal
    (T_vec/T_fund = 2) and the family is anomaly-free. Its Higgs part fails
    (below).
  - The two-flux vacuum (F5 on S⁵, F3 on S³) is stable in its homogeneous
    moduli but leaves a/b free. The one flux that fixes the ratio
    (Freund–Rubin over S⁵ × S³) is Breitenlohner–Freedman unstable (the flux
    test). Since 28 Sep the two-flux vacuum is known to be unstable too
    (Test FVS, below). C₄ carries the
    (10,1,3) and (10,3,1), C₂ a (1,2,2).

**What failed or was withdrawn.**
- *Vacuum selection, the audit.* Every dynamical route inside the construction
  that the audit listed was tested to a decision on 22 Sep
  (`spectral_route_2026-09/AUDIT_2026-09-22_independent.md`, stages A–H).
  None selects the Standard-Model-preserving vacuum.
  - The tree-level "wrong vacuum" verdicts of 21 Sep were truncation
    artefacts: the exact homogeneous spectral action is monotone.
  - The coupled one-loop running on the linear field turns unbounded within
    about two e-folds.
  - On the constrained cone the flow never selects the Standard-Model shape.
  - The Krein reality sector gives the same η/α = −4.
  - a₄ of any Laplace-type operator is a single trace, so no twist, pairing or
    reality sector can change that.
  - The a₆ fibre-curvature coupling is exactly shape-blind (C_R = −27/16·1).
- *Vacuum selection, the 22–23 Sep panels.* No principle that supplies the
  missing signs was found inside or next to the construction, and every
  survivor is a declared EFT term (`SYNTHESIS.md` §4,
  `ADDENDUM_2026-09-23_other_side.md` §2, `ADDENDUM_2026-09-23b_D5.md` §2).
  Closed, with numbers:
  - sector-graded and Krein-weighted traces. This is the f₀ lock: the
    Majorana quartic is tied to the SU(2)_R and Σ kinetic terms
    (`working/P1_ncg.md`), so the Li sign comes only with ghosts. A
    family-graded trace gives the Li sign with healthy kinetic terms only in
    the window 2^{1/4} < r₃/r < √2, where the shape stays (1, −4, 4) and the
    potential is unbounded; supertraces (bosonic finite partners) break the
    f₀ lock but give single traces only, and the D-term prefers spread
    (η/α = −3.2) (`SYNTHESIS.md` §4);
  - Connes–Lott–Elsner under both Krein conventions; grand symmetry and
    twisted triples;
  - running at one and two loops, and the sextet–decuplet mass split (the
    right sign in MS-bar but 12 times too small; the wrong sign under a hard
    cutoff);
  - the most-attractive channel and thermal history (a post-inflation
    PS → SM transition overcloses with monopoles), asymptotic safety
    (index-blind), and the entropy cutoff (f₀ = ln 2 gives g²(Λ) = 7.1);
  - soldering and gauged SO(6,4) (Killing form (24+, 21−)), the non-compact
    54′ sigma model, K(E10) (it replaces the fibre rather than extending it),
    and Ricci-eigenvector and Carroll observers;
  - the stage-3 "other side" candidates: a Krein-negative right-handed sector,
    a family Krein signature (2,1), the spacetime boundary as a selector, the
    monolith's signature-change surface, the 761B junction sign, maximum
    entropy, bosonic partners, and the Lee–Wick, Legendre-duality and GHP
    variants;
  - every candidate derivation of D5: unbroken colour or charge, charge
    superselection, Fock/Bogoliubov vacua, coherent states, the NCG axioms,
    Michel's theorems, a positive-frequency complex structure, Boyle–Farnsworth
    associativity (arXiv:1401.5083) and one-body alignment. Each is equivalent
    to D5, circular, insufficient or dead.
- *The identified reading*, Pati–Salam acting on the metric's own fibre V, is
  excluded (`SYNTHESIS.md` §2.4; `working/P3_structure.md`):
  - the centraliser of the Lorentz image in so(6,4) is 0 (confirmed by the
    referee, `working/P4_referee.md` R1-9);
  - an FRW comoving congruence breaks SU(3) → SU(2) under the congruence
    dictionary;
  - a physical frame that orients the condensate has c₁ ~ 10⁻⁹–10⁻⁵, against
    |c₁₃| ≤ 10⁻¹⁵ from GW170817;
  - soldering is either Lorentz-breaking or Pati–Salam-destroying.

  What selects Pati–Salam among the equal-energy polarisation orbits is
  unitarity of the massless gauge sector (a compact stabiliser), not
  λ_DeWitt. A side result: spacetime parity acts on V as left–right parity.
- *The boundary line* is closed.
  - Stage 3 found that the boundary part of the spectral action, with a
    J-compatible chiral bag, is the Schur-concave mirror of the bulk
    (1 − e^{−tλ²} per active pair) and carries both missing signs, but only on
    the doubled Hilbert space (`ADDENDUM_2026-09-23_other_side.md` §1.1, §2).
  - The physical two-region test, run to a frozen protocol, FAILS
    (`spectral_route_2026-09/RESULTS_2026-09-23_two_region_boundary.md`). As
    M → ∞ an outside mass M·P gives the bag with χ_F = sign P, and the
    stage-3 Γ-even bag is the average of a 0-junction and a π-junction.
    Majorana outsides transfer their own orientation through a linear
    Josephson term −(2/√π)√t Re Tr(S̄ H_in).
  - The custodial-bidoublet outside keeps the rank-one preference exactly
    (for the heat kernel, variant O2, W(H) − W(0) = Σ_j φ(tσ_j²), with
    φ(m) = e^{−m/2} I₀(m/2) − e^{−m} subadditive). But it is exactly
    U(8)-symmetric, so the SM product line ties with entangled rank-one
    lines, and it matters only for Vol/Area ≲ 0.5/Λ. Its wall F² term is
    negative for broken generators under smooth cutoffs; T3 fails for every
    outside under the protocol's both-cutoffs rule.
  - The general reading: a Γ-odd outside cannot be Pati–Salam-invariant, and
    a Pati–Salam-breaking outside either has a larger symmetry that ties
    product and entangled lines, or imprints its own orientation.
  - A fifth dimension removes that premise: a 5D fermion in the 16 has a
    PS-invariant, Γ-odd kink mass. It still does not help. In the 25 Sep toys
    the index-protected chiral zero mode carries the Majorana mass as an
    ordinary 4D mass and keeps the lock, for every wall height and slab width
    tested. The Schur-concave bag wins only without a zero mode, and then only
    for cutoff-thin slabs and one cutoff of two (topology review §5).
- *Topology as a selector* (topology review §4; the monolith's A4 verdict
  stands).
  - Nothing selects the one useful holonomy W_B. On a circle, bosons prefer
    the trivial holonomy and periodic fermions drive the B−L angle to the
    SU(4) centre.
  - On the actual S³/T* and L(3,1) the one-loop energy is monotone in the
    number of twisted weights. This uses the monolith's exact equivariant
    Casimirs and reproduces its 527 and 536. The committed statistics
    orientation selects the trivial vacuum; the textbook orientation selects
    the maximally twisted D-ω-ω, which breaks colour and SU(2)_L.
  - B-I-I wins only in the lens-proxy table, with 2×45 adjoint fermions and
    the textbook sign.
  - The monolith's own "SM Wilson line" B-I-ω acts on ν^c with phase ω², so
    it is incompatible with the ν_R condensate.
- *The Gauss-equation route* (26–27 Sep).
  - S. Austermann's published metric-bundle programme (Phys. Lett. B 877
    (2026) 140447 and six Zenodo papers) takes its dynamics from the Gauss
    equation of a metric section. The review
    (`spectral_route_2026-09/notes/austermann_gauss_2026-09-26/README.md`,
    33/33 checks, not pre-registered) found three defects:
    - the extrinsic signs of his eq. (6) are reversed;
    - his Yang–Mills coefficient vanishes at the section (the isotropy
      Killing vectors vanish there);
    - his fibre curvature (−36, −30) should be −9.
  - He withdrew the gauge content himself on 15–16 Sep (a correction notice
    on his Paper 1 and a pre-registered no-go, doi:10.5281/zenodo.22779766):
    - fibre isometries give only gl(4), so there is no Kaluza–Klein F² for
      Pati–Salam;
    - only an unsoldered internal bundle remains.

    That is external support for the centraliser result, the
    charged-graviton argument and the separated reading.
  - The one lead was that the Gauss block |H|² − |II|² = Σ_α ε_α 2σ₂(A_α)
    has the form of the declared Li term κ(t² − q). It was tested as a frozen
    protocol (`spectral_route_2026-09/RESULTS_2026-09-27_sigma2_gauss_lead.md`,
    10/10 parts pass): **LEAD CLOSED**.
    - Metric sections and the restricted Dirac operator: their normal data
      are fibre-valued, and V carries no B−L = ±2 below V^⊗5. The Majorana
      matrix element needs Clifford grade 5. The fibres are totally geodesic
      (II = 0).
    - Lorentz-invariant spacetime submanifolds are umbilic, hence
      shape-blind.
    - Gauge orbits and cones in the field space give degree −2 in H and
      favour generic shapes. Found in the run and confirmed by a variant
      (not pre-registered): principal U(n)-orbits in Sym²(ℂⁿ) have
      |H|² = |II|², so they are scalar-flat, to machine precision at the 18
      variant points (n = 2, 3, 4, 8).
    - Observer slices are the identified reading, with the anti-Li sign.
  - What survives is an identity: κ(t² − q) = 2κ‖Λ²H‖², the squared
    violation of the rank-one equations. Reading A's sextet term ‖S‖² is the
    squared violation of the product equations. Together they are D5 in
    quadratic form, and D5 stays the declared input.
  - The citation items this raises were applied to Reading A, the
    restatement and P1 on 27 Sep (see [`PAPERS.md`](PAPERS.md)).
- *The enlarged tangent group* (27 Sep, the CM test). Chamseddine and
  Mukhanov (JHEP 03 (2016) 020) get Yang–Mills from the
  spin-curvature-squared action of a tangent group larger than the spacetime
  Lorentz group. On the metric bundle's own tangent space
  ℝ^{7,7} = ℝ^{1,3} ⊕ ℝ^{6,4}:
  - metricity leaves exactly the normal connection free (4 × 45 components,
    SO(6,4)). The graviton is neutral, the mixed components are gauge, and
    the trace gives g₄ = g_L = g_R;
  - SO(6,4) is simple and non-compact, so its only invariant kinetic form is
    the Killing form, of signature (21, 24). With Pati–Salam healthy, the 24
    (6,2,2) directions are Yang–Mills ghosts: the gauged-SO(6,4) item above,
    now in CM's setting;
  - the Majorana–Weyl spinor is one family with no mirror, but its
    SO(7,7)-invariant kinetic term vanishes identically. The covariant one
    gives (4,2,1) and (4̄,1,2) opposite norm (F1, "chirality = double wrong
    sign");
  - one Pati–Salam majorant, Q1's observer polarisation, repairs both. Made
    covariantly constant, it leaves a healthy PS connection and a definite
    fermion form (Reading A's repair again); made dynamical, it gives the 24
    boosts a mass;
  - net: a geometric origin for the PS gauge kinetic term, conditional on the
    majorant and on a Gauss–Bonnet tuning against the Stelle ghost, and no
    dynamics for the vacuum or the magnitudes. Verdict GHOSTS /
    HEALTHY-BY-REDUCTION. Under the frozen rules it is GHOSTS / FAIL, from a
    specification error in the test data that the protocol records.
- *The KK line beyond kinematics* (27 Sep).
  - The Higgs sector cannot come from N's geometry (the hybrid test,
    GEOMETRIC HIGGS OBSTRUCTED).
    - In 8D the family's symmetric bilinears are Λ⁰ ⊕ Λ⁴₊, so only a scalar
      and the 3- and 7-form potentials couple as Yukawas. The metric and the
      stabilising fluxes do not.
    - The scalar channel is SO(10)'s 10 = (6,1,1) ⊕ (1,2,2), so the doublet
      comes with a colour triplet. The doublet is the lighter only if
      a/b < √(5/3) = 1.291, 1.6–2.8 % below the fitted ratio.
    - ν^c is a pure spinor, so its Majorana mass needs the Λ⁴₊ channel (the
      126, via C₃). There the (10,1,3) sits above every other channel, at
      1.4 × 10¹⁸ GeV on the hybrid test's scales (√2 higher after the flux
      doubling), at least 3 × 10⁴ m_R: never light.
  - Nor from the minimal finite spectral action with KK gauge kinetic terms
    (the finite-Higgs test, DEAD).
    - With 1/g_i² = S + K_i, the best top mass is about 185.6 GeV (186.2 with the engine's fixed-scale read-out; 30 Oct audit), against
      172.57 ± 0.29 and a bound of 1.09 GeV.
    - It is worse than test A, because the cutoff moves up. The spectral sum
      rule 3y_t² + y_ν² = 4g² has now failed three times (A, C.1 and this).
    - m_ν3 ≥ 0.12 eV, so Σm_ν ≈ 0.34 eV.
  - The couplings are outside UV control (the threshold test, OUTSIDE
    CONTROL).
    - g ≈ 0.5 puts both radii below the 12D Planck length (M₁₂a = 0.85,
      M₁₂b = 0.64).
    - The dropped power-law terms are a non-universal 9 % of the S⁵ kinetic
      term, and higher-curvature terms are of natural size 11 %. The
      calculable one-loop tower moves ln(a/b) by at most 0.16 % (1.2 % from
      the matching scale), and upward.
    - So no KK coupling ratio or scale is claimed to better than about
      10 %, and the 2 % doublet–triplet question cannot be settled without a
      UV completion.
  - The line fixes nothing: a/b, the fluxes and the couplings are inputs.
  - **No repair** (the KK repair search, 27 Sep; 23 candidates, each refereed).
    - Control is structural. For any gauge field that comes from an
      isometry, (M_D ℓ_K)² V_P f = 2/g², with no Planck mass and no warp
      factor in it. So g ≈ 0.5 forces the internal radii to about the D-dim
      Planck length.
    - Every repair of control or of the ratio is closed: other spaces, free
      quotients (the systole shrinks faster than M_D grows), warping, fluxes,
      species, string readings, Casimir energy, curvature-squared terms and
      the full spectral action.
    - One partial repair survives: the W_B lens quotient
      N3 = (S⁵/ℤ₃ × S³)/ℤ₂.
      - What it fixes: it removes the (6,1,1) partner of the doublet, so
        doublet–triplet splitting becomes geometric, and it makes the
        Majorana carrier colour-blind.
      - What it costs: the ℤ₃ needs J (D5's colour half, entered as
        topology), there is no 4D Pati–Salam phase (so Test M is lost), and
        m_R drops to 10⁶–10¹⁰ GeV.
  - **No stable vacuum** (Test FVS, 28 Sep: (UNSTABLE, UNSTABLE, UNSTABLE) on
    S⁵ × S³, N and N3).
    - The two-flux vacuum has a tachyon at every radius ratio: the S⁵
      "lumpy" harmonic (2,0), with m²a² = −2.632 at ρ = 1.327, i.e.
      |m| ≈ 8 × 10¹⁷ GeV.
    - It survives both quotients. It is even under N's ℤ₂, and its U(3)
      octet is ℤ₃-invariant.
    - (3,0) is also tachyonic on the cover for ρ < 1.39, but N's ℤ₂ removes
      it. Nothing else is unstable up to k, l = 20.
    - This is the flat-space version of the known instability of flux
      compactifications on S^q with q ≥ 5 (Bousso–DeWolfe–Myers).
    - Not blind: the (2,0) tachyon was found by hand at the derivation stage
      and disclosed before freezing.
    - With Freund–Rubin unstable and the other stabilisers closed, the KK
      line has no stable vacuum. The kinematic results above stand; the
      claim that the geometry supports them dynamically does not.
- *Composite force fields from the observer majorant* (28 Sep, Test HLS:
  `spectral_route_2026-09/RESULTS_2026-09-28_hls_composite_gauge_fields.md`,
  DEAD).
  - The idea: the Pati–Salam vectors as the composite connection of the
    majorant sigma model on SO(6,4)/S(O(6) × O(4)), in the sense of hidden
    local symmetry. Scoped in `spectral_route_2026-09/notes/hls_scoping_2026-09-28/`.
  - It is closed kinematically. Tied to the majorant (a ≠ 0), the composite
    vectors are massive, or they break the photon. Weinberg–Witten applies in
    the ordered phase.
  - It is closed dynamically too: the programme's matter cannot induce the
    kinetic terms, because SU(4) is asymptotically free (b₄ < 0) in every
    content. Doing so below M̄_Pl would need at least 13 vectorlike 16 + 16̄
    pairs, or 7 extra (10,1,3) + (10,3,1) pairs, and the construction
    supplies neither.
  - The a = 0 remnant is the separated reading: the majorant is a gauge
    label. So the Pati–Salam gauge fields are elementary with declared
    kinetic terms. On the CM route, the composite part adds a 3–4 %
    threshold.
- *The doublet wall* (`SYNTHESIS.md` §2.3). At the ν_R slot the
  Majorana-induced mass form is positive semidefinite on the up column and
  zero on the down column, with an exact Peccei–Quinn U(1). With spectral
  structure the light doublet is therefore down-type, and vevs for both
  doublets give a visible Weinberg–Wilczek axion, which is excluded.
  - A PQ charge on the Majorana multiplet alone does not make the axion
    invisible. With only the ν_R condensate at m_R, the Z′ eats its phase, and
    the physical axion is (0, v_d, v_u) in the doublet phases, whatever the PQ
    charges. An invisible Pati–Salam axion needs a second high-scale field
    carrying PQ charge (topology review §6).
- *Phase II.* The classical model S2 was **selected, not derived**
  (`canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md`), and the bridge audit of
  9 Sep found no derivation from the metric-bundle premises to the action
  (`audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md`). S2 fails the
  Thomson holdout, needing a 92.44% photon kinetic correction
  (`audits/PHYSICAL_QUANTUM_NEXT_RESULTS_2026-09-08.md`), and its unfitted
  lepton ratio is m₂/m₁ = 1.4389 against 206.77
  (`audits/PREDICTION_DELIVERABLE_2026-09-08.md`). No flavour selector meets
  the requirements (`audits/FLAVOUR_RESTRICTION_RESULTS_2026-09-08.md`).
  Electroweak breaking is not derived: every restricted parent tested on 9 Sep
  selects symmetric endpoints. A direct positive spectral action has no stable
  finite-radius vacuum (`audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10.md`).
- *Predictions.* Nothing is derived. The Higgs mass, family number and
  Yukawas are inputs. The earlier gauge-coupling and lepton-matching negatives
  stand. The one pre-registered pass so far (Test M, below) is a consistent
  completion with one fit and one prediction, not a derivation, and it did
  not survive its pre-registered robustness test (T4, below).
  - The 24 Sep pre-registered tests
    (`spectral_route_2026-09/RESULTS_2026-09-24_predictive_tests.md`) closed
    the three remaining avenues.
  - B (the lock on curved and compact backgrounds): closed. The lock is a
    theorem for completely monotone cutoffs on any background whose gauge
    field acts trivially on the right-handed slots; other healthy cutoffs
    flip only at the cutoff scale.
  - A (the constrained spectral Pati–Salam model with the declared vacuum):
    excluded. Fitting M_h predicts M_t = 181.3 ± 0.6 GeV (181.7 with the fixed-scale read-out; 30 Oct audit); the cause is the
    spectral sum rule 3y_t² + y_ν² = 4g².
  - C (Planck-scale vanishing quartics): M_t = 176.7 GeV (176.9 before the 30 Oct audit), excluded; combined
    with the spectral quartics it is inconsistent.
  - The restatement paper carries all three as Theorem 6.8 and Section 9. It
    has been 29 pp since its 26 Sep revision (revised again on 27 Sep, still
    29 pp); before that it was 26 pp, with the theorem numbered 6.7.
  - The Planck-scale protocol of the same day
    (`spectral_route_2026-09/RESULTS_2026-09-24_planck_scale_tests.md`)
    gave:
    - P (asymptotic safety): INCONCLUSIVE;
    - Q (the multiple-point principle with n = y_ν²/y_t² = 1): DEAD, with
      M_t = 179.4 GeV and M_h = 140.4 GeV;
    - VA: robustly misaligned.
  - A supplementary check, not pre-registered, fitted n to M_h and found
    M_t = 173.26 GeV. That lead became Test M
    (`spectral_route_2026-09/RESULTS_2026-09-25_mpp_parity_top_mass.md`,
    committed 3e2830e).
  - Test M is PASS-SHARP, so ALIVE: the first top-mass test in the programme
    to pass under pre-registered rules.
    - The model: the multiple-point condition λ = β_λ = 0 at M̄_Pl, plus
      parity (LRT content with the triplets), plus n fitted to M_h.
    - Result: M_t = 173.53 GeV against 172.57 ± 0.29. The deviation of
      0.96 GeV is inside the 1.30 GeV bound, with Δ_th = 0.72 GeV from the
      transition scale.
  - Caveats in the record:
    - the robustness cap is met exactly (the W3 matching-scale variants fail);
    - the electroweak vacuum is metastable (λ < 0 from 2.3 × 10⁹ GeV to m_R).
  - **Not robust: T4 FAIL** (25 Sep,
    `spectral_route_2026-09/RESULTS_2026-09-25_T4_testM_robustness.md`).
    - With full-content running, one-loop heavy thresholds and the
      pre-registered transition scale k_tr = M_Pl (where Gk² = 1), the model
      gives M_t = 174.24 ± 0.80 GeV. The deviation is 1.67 GeV against a bound
      of 1.38 GeV.
    - At M̄_Pl the improved treatment gives 173.57 GeV. So Test M's pass rests
      on taking k_tr at the reduced Planck mass; the thresholds are not the
      issue.
  - **Not robust to a covariant Majorana carrier** (Test LD, 27–28 Sep, and
    its addendum Test LD-P; BROKEN after declared numerical deviations).
    - Test M's engine carries the Majorana coupling as a singlet stand-in.
      A renormalisable, PS-covariant carrier, the (10,1,3) Δ_R that the KK +
      finite hybrid requires, gives u^c, and in the parity variant P also Q,
      the same wave-function leg as ν^c. That is +15/4 f² per Δ in β_yt, in
      engine units (f = f_Δ/√2), with f's self term 4 → 17/2.
    - Variant R (Δ_R couples): FAIL. The scan solved all 76 points. On the
      physical branch M_h never exceeds 113.4 GeV, so no n fits
      M_h = 125.20 GeV.
    - Variant P (Δ_L couples too): FAIL (Test LD-P, a pseudo-arclength
      continuation with a guard at the Schur pole).
      - The M_h = 125.20 GeV curve that starts at the legs-off fits turns
        back once the covariant legs reach 36 % of their strength (R: 86 %).
      - Where the full model solves (n = 1.35–3.00), λ(M_t) ≈ −6 to −8 and
        M_t = 128–148 GeV.
    - Legs off, the (10,1,3) content and normalisation alone give
      M_t = 178.8 GeV, with f non-perturbative by k_tr (f = 8.8).
    - The frozen run 1 gave BROKEN, but on a guess-path failure: nothing was
      solved, even with the legs off. Runs 3–4 are declared deviations that
      change only the numerical path.
    - So Test M's ALIVE label holds only for its own (4,1,2) composite
      content, whose Majorana term is not renormalisable. In the hybrid no
      top-mass prediction survives. (37 of the 76 grid points in n stayed
      numerically undecided; on the points reached the trend is monotone.)
  - **The (k_tr, n) map** (27 Sep, TARGET (edge-limited)). Test M's engine,
    unchanged, over k_tr = 10^15–10^19.5 GeV with n fitted to M_h:
    - M_t is within 2σ only for k_tr in 10^16.12–10^17.77 GeV. Neither Planck
      value lies in that window. M̄_Pl is inside only the window that adds the
      engine's own spread (±0.39 GeV, from α_s), and then at its edge; M_Pl
      and T4's √g* band are outside.
    - On the fitted curve M_t ≥ 172.66 GeV at every k_tr (minimum near
      10^16.57 GeV), 0.3σ above the measurement.
    - Below a fold at 10^16.10 GeV no consistent n gives M_h = 125.20 GeV: the
      ν_R-line quartic, run from zero at k_tr, is too small at m_R. So
      criticality at the unification scale Λ ≈ 10^15 GeV is closed too.
    - A principle for the boundary data must therefore supply a new scale 1–3
      decades above Λ and below M̄_Pl, and put n on the fitted curve to about
      0.7 % (n ∈ [1.13, 1.49] if it fixes n alone). The window's lower end is
      fragile against the seesaw input m_ν3.
    - Test M's fit rule converged to that pole at the low scales. The map's
      run 2 validates every fit.
  - **No principle fixes n** (T3,
    `spectral_route_2026-09/RESULTS_2026-09-25_T3A_principles_for_n.md` and
    `…_T3B_zero_parameter_testM.md`; every stage-B label is INCONCLUSIVE,
    none close):
    - the asymptotic-safety fixed-point ratios make the singlet quartic run
      negative, so the model has no ν_R vacuum;
    - the finite geometry is silent;
    - y_τ/y_b under a common admixture gives n = 2.36, M_t = 162.8 GeV and
      M_h = 100.4 GeV.
  - Calibration (the diagnosis §1). The Standard Model alone under the same
    condition gives (172.47, 128.58) GeV, and with λ = 0 alone at
    M_h = 125.20 GeV it needs M_t = 170.95 GeV. So most of the agreement is the
    SM's own near-criticality; the construction shifts M_t by about +2.6 GeV
    at fixed M_h.
- *Why the dynamics come out "close but off"* (the diagnosis, 25 Sep).
  - The misses are systematic and of two kinds with one cause. The spectral
    action is the fermion-induced effective action (Andrianov–Lizzi):
    - its coupling relations are compositeness conditions, which overshoot
      M_t and M_h (A 181.3, C.1 176.7, Q 179.4 GeV; A and C.1 corrected by the 30 Oct audit);
    - it is Schur-convex (Pauli democracy), which gets the one-direction
      structure of the SM exactly wrong: the Majorana orientation, the
      doublet type, and phase II's flavour democracy.
  - Everything that has worked lies outside that class: Planck criticality
    (Test M), heavy tree exchange (J), algebraic axioms (D5) and topology.
  - The proposed fix is a division of labour:
    - axioms on the background fix the *shape* of D_F;
    - the spectral action supplies only kinetic terms and gauge unification;
    - Planck-scale gravitational boundary conditions supply the magnitudes.
  - The one open flavour constraint, the Dąbrowski–Sitarz Hodge condition
    (arXiv:1806.07282), is a non-degeneracy condition that fixes no value.
    Flavour stays an input.
    - The diagnosis first read it as forbidding y_ν = y_t (n = 1) for
      Pati–Salam.
    - Computed on the reading-A vacuum algebra (T3A, 25 Sep), it fails only
      when a Yukawa vanishes or when *both* quark–lepton pairs are degenerate.
      That is what their own §4.1 algebra gives.
    - So n = 1 is allowed whenever y_τ ≠ y_b, as at m_R. The Majorana block,
      which they did not treat, changes nothing.
- *The tests of the diagnosis* (T1–T4, 25 Sep; one page:
  `spectral_route_2026-09/SUMMARY_2026-09-25_dynamics_tests.md`).
  - T1, the topology review's general results:
    - the class-weighted lock is corrected: it holds for a *parallel* D_F,
      and the review's first step was wrong;
    - the charge-bit no-go (with W_B's uniqueness) and the spectral-triple
      orbifold lift are confirmed.
  - T2: Planck-critical boundary data do not supply the vacuum structure
    (MISALIGNED, DOWN-LIGHT). Running from zero at M̄_Pl gives three one-loop
    sign walls:
    - the triplet quartic is negative, so that direction is unbounded;
    - the left–right cross coupling is negative, so a one-sided ν_R vacuum is
      impossible inside the effective theory's window;
    - the Majorana–Dirac box makes the up-type doublet the heavier one.

    The orientation and doublet signs come from fermion boxes, so the
    diagnosis's Pauli democracy reappears in the running.
  - T3 and T4: above (no principle fixes n; Test M FAIL at k_tr = M_Pl).
  - Division of labour, after the tests:
    - magnitudes from criticality need k_tr fixed without using M_t. Since
      the (k_tr, n) map the target is known: 10^16.12–10^17.77 GeV, neither a
      Planck value nor Λ;
    - the bosonic vacuum sector needs its own boundary data (triplet
      self-coupling, a left–right cross coupling or D-parity breaking, and the
      doublet splitting).
    - the gauge fields have had a geometric home since 27 Sep, but only
      kinematically: Kaluza–Klein on N (above), with their couplings as
      inputs outside UV control and, since Test FVS, no stable vacuum. The
      matter stays finite. The Higgs sector has no source (the KK line, the
      Majorana brainstorm). Test M's magnitudes hold only with the
      non-renormalisable (4,1,2) carrier (Test LD).

**The open decision (for the authors, not a calculation).** The 22–23 Sep
work makes both options precise (`SYNTHESIS.md` §5,
`ADDENDUM_2026-09-23b_D5.md` §2). The two-region protocol's FAIL rule
sends the vacuum to option (a), and the 23 Sep Reading A revision is
written that way: it declares the vacuum as a hard constraint
(Assumption `ass:vacuum`) and keeps (b) as the stated alternative
(`spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-23.md` (e)).
- **Either** (a) take the high-scale vacuum as an input, as the spectral
  Pati–Salam literature does, now in an exact form: declare D5 as a hard
  constraint (CCM Def. 2.20 applied to the vacuum), and cut the programme's
  dynamical claims to match.
  - Its cleanest statement presupposes neither U(1)_em nor SU(3): "the
    right-handed Majorana mass is carried by a single state per family, and
    the other seven right-handed states are protected by the unbroken
    symmetry". Once the charges are named, it reads "the Majorana mass
    conserves electric charge".
  - It must be imposed, not approximated. A soft order-one penalty (∝ y⁴)
    cannot beat the −8y² tachyon, and the constrained Standard-Model vacuum is
    not a stationary point of the unconstrained spectral action.
    - Since 27 Sep (the Hessian test) this holds with the Dirac sector
      included: at the physical hierarchy the D5 vacuum is a saddle with six
      Majorana-shape tachyons at −2c₂ (K-units; 30 Oct audit). So D5 cannot be a mere choice of
      background, the way a spacetime topology is. It has to restrict the
      fluctuation space (a hard constraint) or be superselected. The
      superselection version (a holonomy sector that lifts the shape modes)
      has not been tested.
  - The inputs that remain besides that one bit
    (`ADDENDUM_2026-09-23_other_side.md` §4; `SYNTHESIS.md` §3):
    - the doublet splitting;
    - explicit Peccei–Quinn breaking, or another source of m_b;
    - on the extended (1+15, 2, 2) arena, the sign m²(15,2,2) > m²(1,2,2),
      without which a colour-triplet leptoquark is exactly degenerate with the
      Higgs;
    - two f₂Λ² tunings (m_R and v);
    - N_gen = 3;
    - the Yukawas;
    - the reading decisions: the separated reading, and the finite Krein form
      (η_F = χ₋ as in reading A, or η_F = γ_F). Since 26 Sep: with η_F = χ₋
      the literal Lorentzian product has tachyonic neutrinos (Job 1 of the
      Lorentzian jobs). η_F = γ_F with J₋ is healthy and keeps the Majorana
      mass: the unique repair of the reading-A repair protocol. η_F = γ_F with
      J₊ loses the Majorana mass, as found on 22 Sep.
  - The next step on this option is to look for predictions of the
    constrained theory, for example the radial Majorana quartic with the
    boundary relations, run to m_R (`ADDENDUM_2026-09-23_other_side.md` §5).
  - Since 25 Sep the datum can also be stated topologically (topology review
    §3, §7).
    - On the cone, the holonomy sector W_B = exp(4πiY) makes the SM orbit the
      only vacuum orbit and removes the leptoquark sign.
    - It is one canonical, discrete, ghost-free datum. But it needs an
      internal space with π₁ ⊇ Z3 and brane-localised or
      character-compensated families, and the one-loop energy does not select
      it.
    - It is worth it only if an internal space is wanted for other reasons.
- **or** (b) declare a new bosonic functional outside the spectral action
  principle, and test it with the engines in `spectral_route_2026-09/scripts/`.
  - It must evade the lock theorem. A fermion-induced or otherwise
    Schur-convex functional cannot supply the sign without a gauge ghost (in the lock's setting: flat space,
    constant fields, φ = 0; 30 Oct audit).
  - Every principled candidate tried points the wrong way or reduces to a
    declared EFT term (the closed list above, which since 27 Sep includes
    the Gauss-equation route and the enlarged tangent group).
  - The most compressed declared form is the Li-regime finite functional
    "Q9", −c₁ Tr D_F⁴ + c₂ (Tr D_F²)² with c₂ > c₁ > 0 (`SYNTHESIS.md` §3). On
    the minimal arena one sign gives a rank-one Majorana vacuum, an up doublet
    lighter than the down doublet, and m_b = 0 with no axion. But it predicts
    nothing, for a flip of spectral size it breaks Pati–Salam within about 0.3
    e-folds of the cutoff (`working/P4_referee.md` headline 2), and it leaves
    the leptoquark degeneracy on the general arena.
  - The one place inside the class that `SYNTHESIS.md` §4 and §6 item 3 left
    untested, the lock on Wilson-line and Hosotani-type backgrounds, came out
    negative on 25 Sep, as expected. It was settled for every flat connection
    by the class-weighted lock, and in toy form for fifth-dimension walls. Still
    open: non-flat broken-direction backgrounds. In Lorentzian signature the
    lock holds for the one-sided cutoff class (26 Sep: Job 2, then the frozen
    rerun, LOCK HOLDS).
  - The only dynamical sign found anywhere remains non-fermion-induced: heavy
    tree-level exchange, as in test J's (1,1,3) triplet (a declared
    extension).
    - T2 (25 Sep): with Planck-zero boundary data the triplet's own quartic
      runs negative, so the triplet needs boundary data of its own.
    - Given λ_T > 0, the orientation needs only c_T ≈ 0.19, about a tenth of
      the spectral value. The one-sided vacuum still fails, and the light
      doublet comes out down-type.

**Housekeeping.**
- The active paper (Reading A, 60 pp) was brought up to date on 22 Sep: the
  audit's manuscript change list is applied, the two 21 Sep notes that had
  been left out are integrated, and the tree-level vacuum verdicts are
  withdrawn. `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-22.md`
  documents the revision; see also [`PAPERS.md`](PAPERS.md).
- The revision that takes in the 22–23 Sep results (23 Sep, 60 → 69 pp;
  `spectral_route_2026-09/scripts/missing_ingredients_delivery.py` passes
  13/13) is documented in
  `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-23.md`; see also
  [`PAPERS.md`](PAPERS.md).
- The revision that takes in the 26 Sep Lorentzian protocols (69 → 75 pp)
  is documented in `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-26.md`.
  - `spectral_route_2026-09/scripts/lorentzian_repair_delivery.py` passes
    15/15.
  - It adds the mass-shell theorem, the repaired composition and the
    Lorentzian lock remark.
  - It drops the finite Krein form from the input list.
- The revision that applies the pending paper items of 26–27 Sep (27 Sep,
  75 → 77 pp) is documented in
  `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-27.md`.
  - `spectral_route_2026-09/scripts/paper_edits_2026-09-27_delivery.py`
    passes 18/18 (Reading A and P1), and
    `restatement_paper/checks/restatement_delivery_2026-09-27.py` 11/11.
  - The Hessian test settles the CCvS open problem in Reading A and in the
    restatement ("The local question").
  - The Lorentzian lock rerun removes the "formally inconclusive" qualifier.
  - Austermann's withdrawal is cited in all three papers, and his Siegel note
    beside `prop:euclid`.
  - The closed routes gain the enlarged tangent group, and Reading A notes
    the Gauss-block result.
  - No theorem, proposition or remark was renumbered.
- The gauge-field-origin revision (28 Sep; Reading A 77 → 82 pp, restatement 29 → 38 pp) is documented in
  `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-28.md`.
  - It carries the KK line, Test FVS, Test LD with LD-P and Test HLS: restatement §5.1 and §9.3, Reading A's status
    section and certificates A.33–A.40.
  - It was drafted and refereed by a write-up workflow (`spectral_route_2026-09/notes/writeup_2026-09-28/`).
  - `spectral_route_2026-09/scripts/paper_edits_2026-09-28_delivery.py` passes 17/17.
  - No theorem was renumbered.
- The 22–23 Sep notes have their own index,
  `spectral_route_2026-09/notes/missing_ingredients_2026-09-22/README.md`:
  reading order, stage verdicts, and which statements were later corrected.
- The 25 Sep topology review is exploratory and not pre-registered. Its
  scripts run with the 3.12 runtime or any Python with numpy.
  - Three results in it were marked ready to write up after an independent
    check (its §7 item 1): the class-weighted lock, the charge-bit no-go with
    its spectral-triple version, and W_B as the unique canonical colour
    projector. The check is T1 (25 Sep): the lock is corrected (parallel D_F);
    the other two are confirmed.
    - Its proposition–proof write-up, with the replacement for
      `restatement.tex` l.1733–1735, is
      `spectral_route_2026-09/notes/dynamics_tests_2026-09-25/T1_restatement_insert.tex`.
    - It was inserted in the restatement on 26 Sep, as Section 6.4 "Flat
      gauge backgrounds" (`restatement_paper/README.md`).
  - Its three agent reports (`working/agent_A*.txt`) are line-referenced but
    unrefereed. Their "[inferred]" items count only where the review says it
    re-checked them.
- The canon (`canon/`) has not been updated since 9 Sep; see *Trust rules*
  below.

## Read in this order

1. This file.
2. `restatement_paper/restatement.pdf` (DRAFT, 24 Sep; revised 26–29 Sep; cut to the kinematic answer 7 Oct; gauge characterisation of λ added 10 Oct; `rem:sign` added 16 Oct, 41 pp; its submission draft of 22 Oct is `restatement_paper/submission_draft_2026-10-22/`): the whole construction
   restated in one paper, in proposition–proof form. It sets out what the
   fibre selects, what it cannot supply, and the one declared condition on the
   vacuum. See its `README.md`.
3. The "Since 27 September" block of *Where things stand*. Its last entries record that the search for the
   dynamics was closed on 29 Oct; the reasons are in
   `spectral_route_2026-09/notes/dynamics_blueprint_2026-10/NOTE.md` §9. Then
   `spectral_route_2026-09/notes/brainstorm_dynamics_2026-09-28/BRAINSTORM.md` (28 Sep,
   exploratory). The brainstorm explains why the dynamics keep failing (three traps, two habits)
   and gives the screen for new proposals (§3).
4. `spectral_route_2026-09/SUMMARY_2026-09-23_missing_ingredients.md`: the
   22–23 Sep verdict in one page (what was missed, the declared vacuum, the
   two-region FAIL). Then `spectral_route_2026-09/SUMMARY_2026-09-22_return.md`,
   the audit's verdict.
5. `spectral_route_2026-09/notes/missing_ingredients_2026-09-22/`: first its
   `README.md`, then `SYNTHESIS.md` (22 Sep: the one wall, the lock theorem,
   the Li sign, the closed routes), `ADDENDUM_2026-09-23_other_side.md` (the
   wall as a boundary; the connected inputs) and `ADDENDUM_2026-09-23b_D5.md`
   (D5 is not new, not derivable, and one bit). Read the synthesis through the
   two addenda.
6. `spectral_route_2026-09/RESULTS_2026-09-23_two_region_boundary.md`: the
   frozen two-region protocol, and its FAIL below the marker.
7. `spectral_route_2026-09/RESULTS_2026-09-24_predictive_tests.md`: the
   frozen protocol and results of the three predictive tests (24 Sep): B
   closed, and A and C excluded by the top-quark mass. Then the three later
   24 Sep protocols: `RESULTS_2026-09-24_planck_scale_tests.md` (P, Q, VA),
   `RESULTS_2026-09-24_qg_structure_tests.md` (G, U) and
   `RESULTS_2026-09-24_adjoint_parity_tests.md` (J, LR).
8. `spectral_route_2026-09/notes/topology_2026-09-25/TOPOLOGY_AND_BEYOND.md`
   (25 Sep, exploratory). It covers:
   - what topology can and cannot do against the vacuum walls (the
     class-weighted lock, the W_B projection, the charge-bit no-go, Hosotani
     selection, fifth-dimension walls);
   - the monolith's topological sector revisited;
   - a checked literature map of mechanisms beyond the metric bundle.

   Its `README.md` lists the scripts and agent reports.
9. `spectral_route_2026-09/RESULTS_2026-09-25_mpp_parity_top_mass.md`
   (Test M, PASS-SHARP at M̄_Pl; FAIL at M_Pl in T4), then
   `spectral_route_2026-09/notes/dynamics_diagnosis_2026-09-25/DIAGNOSIS.md`.
   The diagnosis explains why the dynamics come out close but off, calibrates
   Test M against the SM's own criticality, and proposes the division of
   labour. Its tests (T1–T5, set out in
   `spectral_route_2026-09/FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md`) were
   run the same day. Read
   `spectral_route_2026-09/SUMMARY_2026-09-25_dynamics_tests.md` (one page),
   then the frozen protocols `RESULTS_2026-09-25_T{1,2,3A,3B,4}_*.md` it
   indexes, and the addendum at the end of `DIAGNOSIS.md`.
10. `spectral_route_2026-09/notes/lorentzian_spectral_action_2026-09-26/README.md`
    (26 Sep scoping review and its outcome), then
    `spectral_route_2026-09/RESULTS_2026-09-26_lorentzian_spectral_action.md`.
    - Job 1 is TACHYONIC-ν: reading A's literal Lorentzian product has
      tachyonic neutrinos.
    - Job 2 is formally INCONCLUSIVE, from an unreachable finite-difference
      tolerance. The rerun with an analytic check,
      `spectral_route_2026-09/RESULTS_2026-09-26_lorentzian_lock_rerun.md`,
      gives LOCK HOLDS.
    - Then `spectral_route_2026-09/RESULTS_2026-09-26_reading_A_lorentzian_repair.md`:
      the unique repair (J₋, γ_F), D_F = χ₊D_L, healthy at every point.
11. `spectral_route_2026-09/notes/austermann_gauss_2026-09-26/README.md`
   (26 Sep): the review of Austermann's published programme, which shares our
   kinematics and takes its dynamics from the Gauss equation. It covers his own
   15–16 Sep retraction of the gauge claims and three further defects. Then
   `spectral_route_2026-09/RESULTS_2026-09-27_sigma2_gauss_lead.md`, the
   frozen test of its σ₂ lead (LEAD CLOSED).
12. The three 27 Sep computations on the sources of dynamics, each a frozen
   protocol with its results appended:
   `spectral_route_2026-09/RESULTS_2026-09-27_physical_hierarchy_hessian.md`
   (SADDLE: D5 must be a hard constraint),
   `spectral_route_2026-09/RESULTS_2026-09-27_planck_boundary_map.md` (the
   2σ window for k_tr is 10^16.12–10^17.77 GeV) and
   `spectral_route_2026-09/RESULTS_2026-09-27_cm_enlarged_tangent_group.md`
   (GHOSTS; healthy only with the Pati–Salam majorant).
13. The 27 Sep KK line, five frozen protocols with their results appended,
   in order: `spectral_route_2026-09/RESULTS_2026-09-27_null_direction_kk.md`
   (WEAKENED: Pati–Salam gauge fields from N, the radius ratio free),
   `…_flux_stabilisation.md` (NO CHIRAL MATTER), `…_hybrid_kk_finite.md`
   (GEOMETRIC HIGGS OBSTRUCTED; the gauge fields with the finite family are
   consistent), `…_kk_thresholds.md` (OUTSIDE CONTROL; the flux doubling)
   and `…_finite_higgs_hybrid.md` (DEAD). Then:
   - the two brainstorms' `SYNTHESIS.md` files in
     `spectral_route_2026-09/notes/majorana_mechanisms_2026-09-27/` and
     `notes/kk_repair_2026-09-27/`;
   - `spectral_route_2026-09/RESULTS_2026-09-27_flux_vacuum_stability.md`
     (Test FVS: the two-flux vacuum is unstable on N and N3);
   - `spectral_route_2026-09/RESULTS_2026-09-27_testLD_covariant_majorana.md`
     and its addendum `…_2026-09-28_testLD_P_joint_continuation.md` (Test LD:
     Test M does not survive the covariant carrier; R FAIL, P FAIL, BROKEN);
   - `spectral_route_2026-09/RESULTS_2026-09-28_hls_composite_gauge_fields.md`
     (Test HLS: the force fields cannot be composites of the majorant; DEAD).
14. The 28 Sep – 9 Oct records, for the record only. The completion line was closed on 7 Oct; the
   8–9 Oct runs were made at the user's request.
   - `spectral_route_2026-09/RESULTS_2026-09-28_declared_input_predictions.md` (Test DIP,
     PREDICTIVE-NULL / ACCOMMODATING);
   - `spectral_route_2026-09/notes/topology_cosmology_2026-09-29/SCOPING.md`;
   - the baryogenesis protocols `RESULTS_2026-09-29_testBAU_baryogenesis.md`,
     `…_testBAU-E_edge_followup.md` and `RESULTS_2026-09-30_testBAU-S_typeII_sign.md`;
   - `spectral_route_2026-09/notes/outside_dynamics_2026-09-30/SCOPING.md`, with its three tests
     `RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md`, `…_testS_superselected_D5.md` and
     `…_testMSigma_mpp_sigma_closure.md`;
   - `RESULTS_2026-09-30_testBAU-D_delta_floor.md` (frozen and closed, then reopened and run on
     8 Oct) and `RESULTS_2026-10-01_testMJ_joint_option1.md` (frozen, closed, then reopened and
     run on 11–12 Nov);
   - the 7–9 Oct search for a source of dynamics: `spectral_route_2026-09/notes/minimal_rep_2026-10/`,
     `notes/ikkt_2026-10/`, `notes/fourteen_directions_2026-10/` and `notes/soldering_2026-10/`, and
     `RESULTS_2026-10-09_testsPprime_QLambda.md` (Tests P′ and Q-Λ);
   - the 10–11 Oct quest for numbers: the scoping notes `spectral_route_2026-09/notes/flavour_scoping_2026-10-10/`,
     `notes/qg_boundary_scoping_2026-10-10/` and `notes/declared_yukawa_scoping_2026-10-10/`, and
     `RESULTS_2026-10-11_testY_declared_yukawa.md` (Test Y);
   - the 11–12 Oct UV-theory line: `spectral_route_2026-09/notes/k2_uv_screen_2026-10-11/` (the global-form screen)
     and `notes/type0prime_ps_2026-10/` (the type 0′ test).
   - the 15–16 Oct λ line: `gauge_metric_paper/README.md` (the fourth version) and
     `gauge_metric_paper/extension_2026-10-15/REPORT.md`, then the follow-up notes listed in the 15–16 Oct entries of
     the "Since 27 September" block.
15. `spectral_route_2026-09/AUDIT_2026-09-22_independent.md`: the dependency
   map, findings, errors E1–E7 and the manuscript change list.
16. [`spectral_route_2026-09/README.md`](spectral_route_2026-09/README.md), then
   its [`INDEX.md`](spectral_route_2026-09/INDEX.md): the batch-by-batch
   timeline and which result corrects which.
17. [`PAPERS.md`](PAPERS.md): every paper, its status and how fresh its PDF is. For the 21–24 Oct work toward
   submission, the `submission` context pack (the readiness pass, the Reading A split, the evidence archive).
18. `spectral_route_2026-09/notes/design_report.md` and `status_report.md`: the
   14 Sep critique the audit leans on.
19. For phase I or II, see the matching context pack below.

## Context packs: gathering the files for a line of work

`context/` holds curated, ordered reading lists, one per line of work.

| pack | use it to |
|---|---|
| `current_state` | get up to speed on the whole programme in about fifteen files |
| `spectral_route` | continue the active research (docs, engines, literature) |
| `reading_a_paper` | work on the integrated Reading A manuscript (sources, the 22 and 23 Sep revisions, the evidence behind them); since 22 Oct it is split, see `submission` |
| `submission` | prepare the papers for posting: the readiness pass, the gauge-metric submission version, the restatement's draft, the Reading A split and the evidence archive |
| `phase2_construction` | work with the 7–10 Sep construction passes (a pass-by-pass index with verdicts) |
| `gate_programme` | work with phase I: canon, frontier gates, ledgers, tooling |
| `monolith` | edit or rebuild the 495-page monolith safely |

```sh
python scripts/tools/context_pack.py                          # list the packs
python scripts/tools/context_pack.py spectral_route           # files in reading order
python scripts/tools/context_pack.py spectral_route --cat pack.md     # one concatenated file
python scripts/tools/context_pack.py spectral_route --bundle out_dir  # copy, keeping paths
python scripts/tools/context_pack.py --check                  # every entry resolves
```

## Where things are

**Do not move or rename anything marked *pinned*.** Scripts open their inputs
by a path relative to the repository root, not by name. Measured on
2026-09-22 by scanning every script: 310 of the 764 numbered scripts build
root-relative paths, over 600 hash pins are keyed by such paths, and about 50
certificates fold the path string itself into a hashed payload. The
reorganisation of 2026-08-17 (see the docstring of
`scripts/tools/reorganise_v94.py` and the comments in
`scripts/tools/gatelib.py`) moved the root documents into folders and left
roughly 180 older certificates unable to resolve their inputs; that damage is
known and has not been repaired. Adding new files is fine, but add nothing to
`canon/`: script 681 copies `canon/*.md` wholesale. `canon/gates.json` and
`canon/GATE_INDEX.md` are the two regenerable canon files, and regenerating
them rewrites canon, so it is a deliberate act rather than routine
housekeeping.

| path | contents | pinned? |
|---|---|---|
| `START_HERE.md`, `PAPERS.md`, `context/` | orientation, the paper register, reading lists | no |
| `README.md`, `STATUS.md` | stable description, generated state | location only |
| `spectral_route_2026-09/` | **phase III–IV, active**: notes, results, scripts, the Reading A paper and, since 22 Oct, its split into three documents (`paper_reading_A_split_2026-10-22/`) | internally; moves only as a unit, and since 23 Sep the `two_region_*` scripts also pin its absolute path |
| `restatement_paper/`, `gauge_metric_paper/` | the restatement and the gauge-metric paper, with their checks, snapshots and submission drafts (see `PAPERS.md`) | internally: their checks open files by path, and the evidence-archive plan keeps these paths |
| `canon/` | normative documents of phases I–II (frozen at 9 Sep) | yes |
| `gates/NNN-NNN/`, `ledger/`, `topics/` | gate records, script ledgers, standing notes (phase I) | yes |
| `scripts/` | 764 numbered certificate scripts, their data sidecars, and `tools/` | yes |
| `audits/` | retrospectives, the 761A/B successor stream, the phase-II passes | yes |
| `workplans/` | 45 historical phase-I prompts and workplans (22 are opened by scripts) | yes |
| `paper/` | the monolith and the two 8 Sep notes; `tectonic.exe` (not in git) | yes |
| `series/`, `overview/`, `spectral_algebra_paper/`, `kinematic_core/`, `short_paper/` | the other papers (see `PAPERS.md`) | yes (scripts read them) |
| `publication/` | the frozen 2026-08-21 deposit build; do not re-run script 489 | yes |
| `output/pdf/` | three PDF mirrors that validators compare with `paper/`, plus the radion benchmark sheet, which is a validator input in its own right | yes |
| nine `*_data/` dirs, `benchmarks/`, `interface_work/` | inputs of specific certificates | yes |
| `tmp/` | phase-II working dirs, pre-edit snapshots, vendored runtimes (some are validator inputs) | yes |
| `numerics/` | the pinned Python environment spec (`requirements.txt`) | no |
| `literature/` | external papers kept locally, each folder with a README of sources, versions and licences (since 26 Sep: `austermann_2026/`) | no |
| `archive/` | superseded copies, backups, the July verification packages, the 2026-09-22 move manifest | no; tooling excludes it |

## Trust rules

- **The canon stops on 9 Sep.** Every canon banner says
  `canon/PROGRAMME_STATUS_2026-09-07.md` is the current status, which is no
  longer true. That document ends at the COMMON_ORIGIN_WILSON pass (9 Sep,
  16:02). It misses the four passes of that same afternoon (from 16:35: the
  far mediator, the branched far cap, the branched absolute vacuum and the
  bridge audit), all of 10 Sep, and phases III and IV. The canon is left
  untouched on purpose, because 28 phase-II validation records pin the hashes
  of canon documents. This file supersedes those banners.
- `canon/LOGICAL_CHAIN_v94.md` and `canon/CURRENT_STATE_LEDGER.md` declare
  themselves stale. The phase-II negatives (the Thomson holdout, the threshold
  test, flavour) are recorded in `canon/PROGRAMME_STATUS_2026-09-07.md` but
  absent from `canon/PREDICTIONS_LEDGER_v94.md`, which still reads as current.
- `canon/GATE_INDEX.md` and `canon/gates.json` were generated on 31 Aug, so
  the gate roll-up in `STATUS.md` counts the phase-I corpus only.
- Absence of a status banner does not mean a document is current. Check
  anything unbannered against the documents above.
- Documents inside the spectral route that were written before 22 Sep cite
  the absolute path `...\v94\workplans\spectral_route_2026-09\`. The folder was
  promoted to the repository root on 2026-09-22 and nothing else changed; read
  those paths as `spectral_route_2026-09/`.
- **Gate 538's naturality bound is suspended.** The bridge audit of 9 Sep
  suspended reliance on it (`audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md`
  l.37–54: four proof problems). It is still printed as GENERAL in
  `spectral_route_2026-09/notes/status_report.md` l.55 and in the gate's RESULT
  section (`gates/500-599/NATURALITY_BOUND_GENERAL_GATE_v94.md`, from l.115).
  Neither document is edited; read both through the bridge audit.
  - **Replaced on 12 Oct** by a compactness theorem
    (`spectral_route_2026-09/notes/lorentzian_naturality_2026-10-12/NOTE.md`, refereed, 13/13 exact checks).
    Statement: a connection built locally and diffeomorphism-naturally from a Lorentzian metric (n ≥ 3), with
    structure algebra of compact type (any dimension, u(1) included):
    - is trivial on Minkowski, de Sitter and universal AdS, and flat on every spacetime locally isometric to them;
    - is, in the frame-associated class, the trivial connection plus a 𝔤-valued composite of the metric;
    - if regular, is flat on FRW and has zero linear field strength around Minkowski.
    In Euclidean signature this fails: the self-dual spin connection, which on S⁴ is the BPST instanton.
    Dimension is not the obstruction; compactness plus Lorentzian signature is. Gate 538's K3 and the overview's
    thm:naturality are also wrong on Kaluza–Klein: KK fields are natural in the total metric together with the
    Killing field, not in the metric alone.
- **"A multi-trace term" is the wrong pointer.** The audit's synthesis
  documents (`spectral_route_2026-09/CANDIDATES_2026-09-22.md` l.118,
  `SUMMARY_2026-09-22_return.md` l.25), this file's open decision before
  23 Sep, and the 22 Sep Reading A source (`sec7_spectral.tex` l.383,
  `sec8_status.tex` l.197) name a multi-trace term as the way out. A double
  trace alone gives η = 0 on the cone. What is needed is the Li sign: a
  negative purity-type single-trace coefficient with a dominant double trace
  (`SYNTHESIS.md` §2.2). Likewise, the audit's "the list of routes inside the
  construction is exhausted" (`AUDIT_2026-09-22_independent.md` l.94) was
  established for one functional form, one fibre-curvature structure, two
  field spaces and one loop (`SYNTHESIS.md` §2.5). The 22–23 Sep panels
  closed most of the remaining routes.
- **`SYNTHESIS.md`'s input list is superseded.** Its §0 item 5 and §3 predate
  the addenda. Read them through `ADDENDUM_2026-09-23_other_side.md` §4 (the
  Majorana-shape sign is D5) and `ADDENDUM_2026-09-23b_D5.md` §2 (D5 is one
  bit). The first addendum's §1.2 claim that this identification is new is
  withdrawn by the second, in a correction box inside §1.2.
- **Reading A's `sec:vacuum` overstates order one before the 23 Sep
  revision.** The 22 Sep source (`sec7_spectral.tex` l.197–205) says the ν_R
  direction "is selected by the order-one axiom" and that this choice is not
  an input. Order one alone admits ν_R e_R, u_R ν_R and u_R e_R Majorana
  entries. The selection needs order one together with CCM's photon condition
  (the photon condition alone suffices on the Majorana block), and after the
  lock theorem the choice is an input (`ADDENDUM_2026-09-23b_D5.md` §1).
- **The restatement paper's summary overstated test B (24 Sep draft; fixed).**
  - The 24 Sep draft (`restatement_paper/before_2026-09-26/restatement.tex` l.1734–1735) said the spectral action
    disfavours the SM shape "for every completely monotone cutoff on any curved or compact background".
  - Its own Theorem (`thm:lockcurved`, l.985–994 there) requires the gauge background to act trivially on the
    right-handed slots.
  - The 25 Sep class-weighted lock (an argument, topology review §2) covers every flat connection, for completely
    monotone cutoffs. Non-flat
    broken-direction backgrounds remain open, as the paper's open problem (a) says (`restatement.tex` l.2478; it was
    (b) before the 7 Oct cut).
  - Fixed: the 26 Sep revision carried the trivial-action hypothesis into the curved-background claims, and the 7 Oct
    cut states Main Theorem E for flat space and constant fields, with Remark rem:lockscope stating the
    curved-background extension and its condition (checked 12 and 21 Oct: `restatement.tex` l.218–231, l.246–251,
    l.1794–1801 and l.2424–2428). *Pointers corrected 24 Oct: the line numbers above are the 24 Sep draft's.*
- **The monolith's topological sector has errors the manuscript does not flag**
  (topology review §1, §4; agent A1 §C). The monolith is frozen and was not
  edited.
  - Its "SM Wilson line" W = (diag(ω,ω,ω,1), 1, diag(ω,ω²)) (thm:Wilson,
    l.11301) acts on ν^c with phase ω². A constant ν_R vev is therefore not
    allowed in that sector. Only the colour part (class B-I-I) is compatible.
  - Its "centre resolution" (l.26581–26647) gets ΔV < 0 from the textbook
    statistics orientation that rem:orientation-status rejects.
  - On its own actual quotient S³/T*, that textbook orientation selects the
    maximally twisted sector D-ω-ω, not the SM.
- **"Order three touches so(4)" is stale in three summaries** (found 12 Oct, so(4) report §1). The
  overview's `thm:reach` (l.731), `canon/LOGICAL_CHAIN_v94.md` Layer 2 (l.217) and the monolith's
  summary (l.284) say the metric's reach touches so(4) at derivative order three. The monolith body
  proves the opposite: order three reaches nothing (Prop `order3-vanishes`, Observation
  `stratification`), the first reach is at order four, and so(4)/ρ(so(3)) stays unreached up to
  order four. Read the three summaries through the body. None is edited: all three are hash-pinned.
- **"The Euclideanisation is the observer polarisation" is scoped (16 Oct).** The 18 Sep reading of Q1 and Q4
  (`spectral_route_2026-09/RESULTS_2026-09-18_euclideanisation_uniqueness.md`, Q4.5 and the verdict) recurs in
  documents that are not edited here: Reading A's prop:euclid, introduction and A.10–A.11; the restatement's "the
  observer's Euclideanisation" (rem:lambda, sec:type, sec:finitegeom); and the 13 Oct signature-transition note.
  Within ultralocal contours (the flip of the trace, Q4's class) they stand. As statements about the physical,
  gauge-covariant contour they do not: that contour polarises only the physical quotient, and no completion of it is
  an observer polarisation. Read them through `spectral_route_2026-09/notes/covariant_contours_2026-10-15/NOTE.md`
  §0 item 3 and its §6 table. The Q4 file carries a dated banner, and its row in `spectral_route_2026-09/INDEX.md`
  the correction.
- The foundation contract, `canon/FOUNDATION_CONTRACT_v94.md`, remains the
  dependency ledger for phase-I claims.

## Environment

- Python 3.11 with `numerics/requirements.txt` serves the phase-I
  certificates. The spectral route's first batches (16–17 Sep) also ran on
  3.11.9 with numpy 2.3.3.
- **Everything later needs CPython 3.12**, because the vendored wheels are
  cp312. Scripts load those packages by a path relative to themselves: the
  spectral-route scripts from 18 Sep onwards use
  `spectral_route_2026-09/scripts/_deps/` (created 18 Sep, Python 3.12.14,
  numpy 2.5.3, sympy 1.14.0), the 10 Sep phase-II checkers use
  `tmp/restriction_runtime_2026-09-09/`, and several 761A/B and phase-II
  certificates use `tmp/gate761a_interval_deps/`. The trees are on disk but
  not in git; `spectral_route_2026-09/README.md` says how to recreate them.
  The exception is the 22–23 Sep work: 32 of the 33
  `spectral_route_2026-09/scripts/two_region_*` scripts, and those scripts
  under `spectral_route_2026-09/notes/missing_ingredients_2026-09-22/working/`
  that use `_deps` (directly or through their `*_common.py` modules), load it
  by its absolute path on this machine.
- The 3.12 interpreter on this machine is
  `<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe`.
  The Windows launcher (`py -0`) lists only 3.13 and 3.11, so a bare `python`
  cannot import the vendored packages.
- LaTeX: the monolith builds with `paper/tectonic.exe`, which is not in git.
  The other papers build with MiKTeX `pdflatex`.
- Git: history is local. Commit `ac32fbb` (2026-09-22) records the tree as it
  was before this reorganisation, and the commit after it records the
  reorganisation; `archive/MOVES_2026-09-22.md` lists every move. The GitHub
  remote `origin` has not been pushed since 2026-08-04.

## Glossary

The terms the status summary above is written in.

| term | meaning |
|---|---|
| DeWitt fibre, λ_DeWitt | the space of metrics at a point, with the DeWitt family of metrics on it; λ_DeWitt is that family's parameter, and −1/2 is the value the programme selects |
| inertia (6,4) | the signature of the fibre metric: six positive and four negative directions |
| reading A | the choice (J₊, χ₋) of real structure and Krein fundamental form, i.e. KO-dimension (6,6): the reading that keeps the ν_R Majorana mass and the Sym²(16) = 10 ⊕ 126 Dirac menu. Fixed on 17 Sep. (χ₋ is the Krein form β_F, not the grading γ_F.) Its literal Lorentzian product has tachyonic neutrinos (26 Sep, Job 1 of the Lorentzian jobs); the repaired Lorentzian datum is (J₋, γ_F) with D_F = χ₊D_L (26 Sep repair protocol) |
| repaired datum (J₋, γ_F) | the 26 Sep Lorentzian repair of reading A (`spectral_route_2026-09/RESULTS_2026-09-26_reading_A_lorentzian_repair.md`): finite real structure J₋ = γ_FJ₊ and Krein form γ_F, the paper's product rule, D_F = χ₊D_L (≅ Barrett's iD_E). Finite (m,n) = (6,2), total (2,0). Every shell is physical with the Euclidean masses; there are Majorana–Weyl spinors; the kinetic metric is definite on all states. The Euclidean D_E = χ₋D_L = γ_FD_F is unchanged |
| finite spectral triple, CCvS | the algebraic data (algebra, Hilbert space, Dirac operator) of a noncommutative geometry; CCvS is the Chamseddine–Connes–van Suijlekom Pati–Salam model the reconstruction reproduces |
| framed observer | an observer with a chosen spatial frame; it supplies the complex structure whose stabiliser is the Standard Model group. In the separated reading it is a gauge label, not a supplier of dynamics |
| identified vs separated reading | *identified*: Pati–Salam acts on the metric's own fibre V (excluded on 22 Sep: the centraliser of Lorentz in so(6,4) is 0). *Separated*: the Pati–Salam bundle is separate from the fibre, so the observer data are gauge labels and λ_DeWitt = −1/2 is a statement about gravity |
| special seed, general seed | two starting points for fluctuating the finite Dirac operator; their images have 20 and 40 real coordinates |
| cone | the constrained 20-coordinate image, viewed as a submanifold (with its pullback metric) of the linear field |
| a₂, a₄, a₆ | heat-kernel coefficients: the terms of the spectral action's expansion in the cutoff |
| η, α | the two coefficients of the composite's quartic shape; their ratio decides which vacuum direction is preferred, and η = −4α at the cutoff |
| ρ, f₀, g, λ, y_M | b/a², the cutoff function at zero f(0), the gauge coupling, the scalar quartic and the Majorana Yukawa |
| Krein / ρ-adjoint sector | a version of the twisted extension using an indefinite inner product, with positive kinetic signs |
| single-trace theorem | a₄ of any Laplace-type operator is one trace over the finite space, which is why no twist or reality sector changes η/α |
| Schur convexity, the lock | a function of a spectrum is Schur-convex if it respects the majorization order. Positive single traces Tr F(D†D) with F convex are, so the rank-one (SM) Majorana spectrum is their fixed-norm maximum: the "one wall". The lock theorem (`working/P4_referee.md` R1-12) extends this to every cutoff F, in flat space with constant fields and one Dirac-type sector: preferring the SM vacuum needs a negative gauge form factor (a ghost) below about 2m_R |
| f₀ lock | under any gauge-invariant sector weighting of the trace, the Majorana quartic is tied to the SU(2)_R and Σ kinetic terms, so flipping its sign makes those fields ghosts |
| Li sign | the sign pattern of Li (1974): a negative purity-type single-trace quartic held up by a dominant positive double trace. It gives η > 0, and so prefers the SM direction on the cone (`SYNTHESIS.md` §2.2) |
| D5 | the maximality premise of the KO-6 (Cartan) paper: the Majorana line is the one with the largest first-order equalizer (24 on the rank-one Segre orbit, against 13 on Schmidt-rank-two lines). The same datum as CCM Prop. 2.11 with the photon condition, and as purity of the pure spinor. Since 23 Sep it is the programme's one vacuum datum, and it is one bit |
| two-region test | the 23 Sep frozen test (`spectral_route_2026-09/RESULTS_2026-09-23_two_region_boundary.md`): does a physical outside phase beyond a flat interface make the spectral-action interface term select the SM Majorana vacuum, independently of the outside's orientation and without a wall ghost? Verdict FAIL |
| stages A–H | the eight tests of the 22 Sep independent audit |
| class-weighted lock | the 25 Sep extension of the lock to flat connections (topology review §2). The constant finite Dirac operator commutes with the holonomy, so for completely monotone cutoffs the spectral action is a positively weighted sum of single traces, one per holonomy class, and rank one stays the fixed-norm maximum inside every class. Checked independently on 25 Sep (T1): the result holds for a *parallel* D_F (the review's "[A_μ, D_F] = 0" step is corrected); on S¹ × ℝ³ any non-increasing cutoff suffices |
| multiple-point principle (MPP), criticality | the Planck-scale boundary condition λ = β_λ = 0 at the transition scale k_tr ≈ M̄_Pl (Froggatt–Nielsen). The Standard Model's measured couplings sit close to it (SM alone: M_t = 172.47 GeV, M_h = 128.58 GeV). In the diagnosis, the stand-in for the gravitational boundary conditions that should fix the magnitudes |
| Test M | the 25 Sep frozen test (`spectral_route_2026-09/RESULTS_2026-09-25_mpp_parity_top_mass.md`): the MPP at M̄_Pl with parity-completed PS content (bidoublet, X_R, X_L, T_R, T_L) and n = y_ν²/y_t² fitted to M_h. It predicts M_t = 173.53 GeV: PASS-SHARP, ALIVE. Not robust: with the pre-registered k_tr = M_Pl and one-loop thresholds it gives 174.24 GeV, FAIL (T4) |
| T1–T4 (dynamics tests) | the 25 Sep frozen tests of the diagnosis (`spectral_route_2026-09/SUMMARY_2026-09-25_dynamics_tests.md`): T1 the topology review's general results; T2 the vacuum structure under Planck-critical data; T3 principles that could fix n (stage A) and Test M at those values (stage B); T4 Test M's robustness |
| Lorentzian jobs | the 26 Sep frozen protocol `spectral_route_2026-09/RESULTS_2026-09-26_lorentzian_spectral_action.md`. Job 1: reading A's Lorentzian mass shells, TACHYONIC-ν (every neutrino shell non-real; quarks and charged leptons physical). Job 2: the lock for the Feynman spectral action of the Dang–Wrochna cutoff class, formally INCONCLUSIVE (an unreachable finite-difference tolerance), in substance holding (0 counterexamples in 90 000). Its frozen rerun with an analytic check and a fresh seed (`RESULTS_2026-09-26_lorentzian_lock_rerun.md`) gives LOCK HOLDS |
| Gauss block, σ₂ test | for a submanifold M ⊂ N, B(M) = \|H\|² − \|II\|² = Σ_α ε_α 2σ₂(A_α), with H the mean curvature, II the second fundamental form and A_α the shape operators; the Gauss equation reads R_M = R_N^tan + B(M). The σ₂ test (27 Sep, `spectral_route_2026-09/RESULTS_2026-09-27_sigma2_gauss_lead.md`) asked whether a Gauss block of the construction supplies the Li term κ(t² − q) = 2κσ₂(HH†): LEAD CLOSED |
| Austermann (PLB 2026) | S. Austermann, Phys. Lett. B 877 (2026) 140447, and six Zenodo papers: a published metric-bundle programme with our kinematics and Gauss-equation dynamics. He withdrew its gauge claims, the Gauss-equation Yang–Mills term included, on 15–16 Sep (doi:10.5281/zenodo.22779766). Review: `spectral_route_2026-09/notes/austermann_gauss_2026-09-26/`; sources: `literature/austermann_2026/` |
| Hessian test | the 27 Sep frozen protocol `spectral_route_2026-09/RESULTS_2026-09-27_physical_hierarchy_hessian.md`: the Majorana Hessian of the spectral potential on the general-seed fluctuation space (bidoublet, colour matrix, precursor; 40 real coordinates). SADDLE at the physical hierarchy (six shape tachyons at −2c₂ in the units of K, −2M_R² physically); CCvS's point is exactly marginal |
| (k_tr, n) map, W_exp | the 27 Sep frozen protocol `spectral_route_2026-09/RESULTS_2026-09-27_planck_boundary_map.md`: Test M's engine over the transition scale and n. W_exp is the set of k_tr with \|M_t − 172.57\| ≤ 0.58 GeV at M_h = 125.20 GeV: 10^16.12–10^17.77 GeV. Label TARGET (edge-limited) |
| CM test, majorant | the 27 Sep frozen protocol `spectral_route_2026-09/RESULTS_2026-09-27_cm_enlarged_tangent_group.md`: Chamseddine–Mukhanov's enlarged tangent group for the metric bundle, SO(7,7) ⊃ SO(1,3) × SO(6,4). A majorant is a positive-definite form on the normal space ℝ^{6,4}; its stabiliser is S(O(6) × O(4)), Pati–Salam. Verdict GHOSTS / HEALTHY-BY-REDUCTION |
| null-direction space N, the KK line | N = (S⁵ × S³)/ℤ₂: the unit section of the DeWitt null cone in ℝ^{6,4}, cut by the observer's majorant, divided by the antipodal map (with a twisted spin structure). Its isometry group is Pati–Salam, so Kaluza–Klein reduction on N gives PS gauge fields without charging the graviton. The KK line is the five frozen protocols of 27 Sep built on it (`spectral_route_2026-09/RESULTS_2026-09-27_null_direction_kk.md`, `…_flux_stabilisation.md`, `…_hybrid_kk_finite.md`, `…_kk_thresholds.md`, `…_finite_higgs_hybrid.md`) |
| flux doubling | the threshold test's tree-level correction: in the flux vacuum the covariant flux term contributes to the gauge kinetic term as much as the metric does, so g₄² = 6/(M̄_Pl a)² and g_L² = 4/(M̄_Pl b)² (the KK test had 12 and 8). The KK scales rise by √2 |
| hybrid | gauge fields from Kaluza–Klein on N and the chiral family from the finite space (Killing spinors of N, no internal Dirac operator). Its Higgs is either geometric (obstructed, the hybrid test) or finite (DEAD, the finite-Higgs test) |
| N3, W_B lens quotient | N3 = (S⁵/ℤ₃ × S³)/ℤ₂, with the ℤ₃ generated by W_B = diag(ω,ω,ω,1) acting on S⁵ as the Hopf ℤ₃. π₁ = ℤ₆; isometry SU(3) × U(1)_{B−L} × SU(2)_L × SU(2)_R. It keeps only colour-triality-0 harmonics, so the (6,1,1) partner of the doublet and the coloured Majorana components drop out. The KK repair search's one partial repair (`spectral_route_2026-09/notes/kk_repair_2026-09-27/`) |
| Test FVS, lumpy mode | the 28 Sep frozen protocol `spectral_route_2026-09/RESULTS_2026-09-27_flux_vacuum_stability.md`: the linear stability of the two-flux vacuum of S⁵ × S³ against every harmonic (k, l). The lumpy mode (2,0) is a quadrupolar deformation of S⁵, constant on S³, with m²a² = −2.63 at ρ = 1.327 and negative at every ρ. Verdict (UNSTABLE, UNSTABLE, UNSTABLE) on S⁵ × S³, N and N3 |
| Test LD, leg drag | the 27–28 Sep frozen protocol `spectral_route_2026-09/RESULTS_2026-09-27_testLD_covariant_majorana.md`: Test M with the PS-covariant (10,1,3) Majorana carrier, whose Yukawa gives every component of F^c, u^c included, the same wave-function "leg" (15/2 f² in engine units). Variant R FAIL (no M_h fit: at most 113.4 GeV); variant P FAIL (the addendum Test LD-P, `…_2026-09-28_testLD_P_joint_continuation.md`: pseudo-arclength continuation; the M_h = 125 GeV curve turns back at 36 % of the leg strength); verdict BROKEN after declared numerical deviations |
| Test HLS, hidden local symmetry | the 28 Sep frozen protocol `spectral_route_2026-09/RESULTS_2026-09-28_hls_composite_gauge_fields.md`. It asks whether the PS vectors can be the composite connection [g⁻¹dg]_h of the majorant sigma model (hidden local symmetry, Bando–Kugo–Yamawaki), with kinetic terms induced by loops (the compositeness condition 1/g²(Λ_c) = 0). Verdict DEAD: massive or photon-breaking once tied to the majorant; not inducible with the programme's matter (N_min = 13 vectorlike 16 + 16̄ pairs) |
| M₁₂, Λ_s, OUTSIDE CONTROL | the 12D Planck mass (M₁₂¹⁰ = M̄_Pl²/(π⁵a⁵b³)) and the 12D strong-coupling scale. OUTSIDE CONTROL is the threshold test's label for a question whose answer lies inside the uncontrolled UV corrections (radii below 1/M₁₂, power-law terms 9 %, higher-curvature terms about 11 %) |
| k_tr | the transition scale at which the Planck-scale boundary condition is imposed. Test M used the reduced Planck mass M̄_Pl = 2.4 × 10¹⁸ GeV; T4 pre-registered M_Pl = 1.2 × 10¹⁹ GeV, where the dimensionless Newton coupling Gk² reaches 1. The choice moves M_t by 0.5–0.7 GeV. The (k_tr, n) map (27 Sep) puts the 2σ window at 10^16.12–10^17.77 GeV, with no consistent fit below 10^16.10 GeV |
| W_B | the Wilson line exp(2πi(B−L)) = exp(4πiY) = diag(ω,ω,ω,1) ⊗ 1 ⊗ 1, the order-3 centre element of the SM group (the monolith's class B-I-I). It is the unique holonomy that keeps SU(3)×SU(2)_L and a Higgs zero mode while leaving only leptonic components of the (4,1,2) precursor, so on the cone it makes the SM orbit the only vacuum orbit. A projection, not a selection: the one-loop energy does not choose it |
| S2 | the classical model selected in phase II: a carrier-only graph with a size field, 312 coefficient scalars, a Pati–Salam edge and a Wilson–Higgs edge |
| the Card | the frozen parameter card of the selected reference: the committed arrays and selector values (at b = 1, θ = 1) at which phase II's prediction tests were run |
| gate | a pre-registered investigation: question, method, kills and exits frozen before computing, with a certificate script |
