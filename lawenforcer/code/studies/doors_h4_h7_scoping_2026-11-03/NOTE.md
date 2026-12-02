# Doors H4 and H7 of the dynamics blueprint: scoped and graded (3 November 2026)

*Requested on 3 Nov by the session that started this one: "Scope and grade the two unrated doors H4 and H7 of the
dynamics blueprint, so that every door on the record's open list has a grade. This is a scoping note, not a
computation campaign."*

- *Status: scoping, not pre-registered. Four small exact checks, all ALL PASS:*
  - *`working/lemma_f_checks.py`, run 2. Run 1 stopped at an import error and is kept as
    `working/lemma_f_checks_run1_output_import_error.txt`.*
  - *`working/gauge_plane_check.py`, run 1.*
  - *`working/frame_plane_check.py`, run 2 (run 1 had J0–J3 only), written after the referee's round-1 item M1. It
    reproduces the referee's checks R7 and rc2 with an independent code and other covectors, and adds J4.*
  - *`working/gauge_plane_variants_check.py`, run 1, written after round 2. It reproduces the referee's rc3 T1–T4 with
    other covectors.*
- *Refereed in two rounds, all items accepted; §7 gives the dispositions.*
  - *Round 1 (`working/referee.txt`, on the 12:50 draft, kept as `working/NOTE_draft_1250_as_refereed.md`): 4
    MUST-FIX, 7 SHOULD-FIX and 22 MINOR. The main changes:*
    - *H7 is split into the record's uses, CLOSED (theorem), given 𝒦, on Lemma G, and its PS-charged spin-two
      content, MODEL-BUILDING;*
    - *the frame-field corner is closed by the joint gauge planes;*
    - *the record's Coleman–Mandula uses are named, with their H7-free legs.*
  - *Round 2 (`working/referee_round2.txt`, on the changed parts of the 14:32 draft): 2 MUST-FIX, 3 SHOULD-FIX and 8
    MINOR, none of them changing a grade or a count. The main changes:*
    - *Lemma G's hypothesis now covers unimodular and Weyl-transverse gravity;*
    - *"frames" is narrowed to the vector frames and scalar time functions computed, with a second metric's case
      added and closed into H7b;*
    - *the fakeon branch is filed in H7b.*
- *The record edits in §8 (PROPOSED_EDITS) were APPLIED on 3 Nov at the author's request; §8's header lists what went
  in and every difference from the drafted text. No paper, canon/ or PAPERS.md was edited, and nothing is committed.*
- *Record sweeps by two read-only agents: `working/sweep_A_loop_rs.txt` (the vacuum-bit loop, START_HERE, the
  restatement, SPEC, the gauge-metric paper, canon/) and `working/sweep_B_notes.txt` (the other notes). The core
  files were read directly (§1).*
- *Aliases (paths from this folder):*
  - *BP = `../dynamics_blueprint_2026-10/NOTE.md`; SPEC = `../dynamics_blueprint_2026-10/SPEC.md`;*
  - *LN = `../lorentzian_naturality_2026-10-12/NOTE.md`; H3N = `../door_h3_nonlocal_2026-10/NOTE.md`;*
  - *FD = `../framework_design_2026-10-26/NOTE.md`; FPS = `../h7_sigma_fp_2026-10-29/NOTE.md`;*
  - *OA = `../obstruction_audit_2026-10-28/NOTE.md`; NC = `../necessary_conditions_2026-10-28/NOTE.md`;*
  - *LR = `../dynamics_last_round_2026-10-27/NOTE.md`; ITL = `../indefinite_trace_lemma_2026-10-28/NOTE.md`;*
  - *CR = `../creative_round_so10_2026-10-29/NOTE.md`; BS = `../brainstorm_dynamics_2026-09-28/BRAINSTORM.md`;*
  - *ST = `../signature_transition_2026-10-13/` (its referee report is `working/referee_report.txt`);*
  - *VBL = `../vacuum_bit_loop_2026-10/`; RS = `restatement_paper/restatement.tex` (repo root), cited by line on 3 Nov;*
  - *GM = `gauge_metric_paper/gauge_metric.tex` (repo root);*
  - *SH = `START_HERE.md` (repo root).*
- *Tags: [R] record (file and line); [A] short argument made here; [C] computed here; [L] literature, with how it was
  checked; [I] inference.*
- *Everything here is about the constructions and routes tested, not about nature.*

## 0. Result

**H4 closes. H7 splits in two, as H3 and H8 did: the record's uses of it close, and the PS-charged spin-two content it
would admit is MODEL-BUILDING. Neither door moves a declared input, nothing survives the screens, and no kill test is
named.**

- **H4 (regularity): CLOSED (data), given 𝒦.** Like H3's non-local rules (BP l.854), the door reduces to H5.
  - Rules that are differentiable at the flat metric in H3N's sense, its (P2) and (P3) (H3N l.113–118), have zero
    linear field strength, whatever their jet order or class. This is H3N's Proposition 1(c), refereed: "This needs
    neither (R) nor class B, so local non-regular rules that are differentiable at η are covered too, which is H4's
    clause (a)" (H3N l.176–178) [R].
  - Clause (b) is not needed (**Lemma W**, §2.3 [A]). For any structure group whose adjoint action preserves a
    positive-definite inner product, LN Theorem A's flatness holds with any number of components and any lift of the
    isometries. That condition says exactly that a positive Yang–Mills term invariant under the whole structure group
    exists, which is what H0a asks of a gauge field. It holds for every group with Lie algebra su(4), su(2) or their
    sum, and a variant needs no condition at all for a compact semisimple algebra plus a centre of dimension at most
    one, such as u(1)_{B−L}. So Proposition 1 covers such "wild" groups too.
  - What is left is the rules that are not differentiable in that sense: no first variation at η, a non-linear first
    variation, or a linear one that is discontinuous or fails (P3). Non-local rules whose F⁽¹⁾ has a non-tempered
    kernel, which Proposition 1 does not take (H3N l.114–115), go with them.
    - The first two have no linear field strength, which H5 asks for (BP l.184–185). The other two have one that
      Proposition 1 does not reach.
    - All of them, like every functional of the metric, have no quanta of their own: H3N's condition C2 "fails by
      definition, for every functional of the metric, local or not" (H3N l.75, l.233–236) [R].
    - This last step is definitional. The obstruction audit already noted that C2 "would equally close NG-G1's local
      door" (OA `working/G_work/G_report.txt` l.251–252), and without a usable linearisation it is the only criterion
      left.
  - No non-regular construction exists in the record. For natural bundles, finite order and regularity are automatic
    (Palais–Terng 1977; Epstein–Thurston 1979; KMS 20.7 and 22.1), as the specialness audit cites them
    (`../specialness_audit_2026-10-25/NOTE.md` l.644–645; its `working/naturality_literature.txt` l.16–19) [R; L
    through KMS]. That literature concerns bundle functors on the diffeomorphism category, not metric-natural rules.
- **H7 (the spin-two premises): split into H7a, the record's uses, and H7b, the content it would admit.**
  - **H7a: CLOSED (theorem), given 𝒦.**
    - The record uses H7 in two ways (§3.1).
      - Four uses put Pati–Salam on the metric's own fibre V: NG-G2's "any other way" (BP l.254–256), `cor:separate`
        (RS l.1307–1333), ITL's horn 1 (ITL l.298–301; on V given the Clifford compatibility the record states) and
        FD §7's pointer P1 (FD l.197).
      - The others invoke H7's Coleman–Mandula clause against identifying an internal algebra with spacetime symmetry
        (graviweak; conformal symmetry), and design-report Fact 2(b) invokes the soft theorems.
    - **Lemma G** (§3.3 [A]; checks G1–G4 and J0–J4; the referee's R3, R3b, R7, rc2 and rc3).
      - Take a theory whose local symmetries that shift h are those of Diff, TDiff (unimodular), WTDiff or
        Diff × Weyl: the gauge structures the record considers with 𝒦 (SPEC l.81–84). A compact connected group
        acting pointwise and linearly on h must preserve every pure-gauge plane.
      - For Diff only the scalars do. For the others the maps that do form a solvable algebra with real spectra.
        Either way the group acts trivially.
      - Lorentz invariance of the vacuum is not used, and breaking by Lorentz scalars does not matter.
      - A dynamical vector frame or a scalar time function does not change this. The joint planes of h and the frame
        have a solvable stabiliser with real weights, or only the scalars.
      - A second metric f, or any field that diffeomorphisms shift as they shift h, is different. The difference
        h − f is gauge-invariant, and the planes leave a compact group free to act on it (check B1; the referee's rc3
        T4). That case closes on the kinetic form or by Lemma F, and what remains is H7b's content (§3.3).
    - **Lemma F** (§3.3 [A]; checks F1–F4) gives the same for any dynamics, given H0b and H2.
      - No non-trivial action of a connected compact group on V is normalised by the Lorentz image ρ_V(SO₀(1,3)).
        So in a Lorentz-invariant vacuum with a compact gauge group, the identity component acts trivially on V.
      - Lemma G needs no Lorentz-invariant vacuum. Lemma F needs no diffeomorphism invariance, and it covers massive
        spin two, which has no gauge planes.
    - The Coleman–Mandula uses (§3.4):
      - graviweak closes on H7-free legs in the record: complexification (RS l.1418–1419; LN Prop. E), and "no real
        Lie homomorphism so(1,3) → so(4)" (`../so4_soldering_2026-10-12/REPORT.md` l.8; RS l.1412);
      - Fact 2(b) closes by Lemma G;
      - the conformal identification is H8's protection question. Its identified-reading branch closes by Lemma G.
        Its other branch closes only on "the tower scale breaks scale invariance anyway"
        (`../door_h8_unitary_reps_2026-10/NOTE.md` l.477–478), an [I] there. H7a's theorem does not cover that
        branch, which stays as H8N left it.
    - What only H7 still excludes is a symmetry that mixes internal and spacetime indices momentum by momentum on an
      interacting S-matrix. That is Coleman–Mandula's own domain, and on a massless graviton's helicity pair it would
      need an su(2) (§3.4). No record route rests on it alone. Konstein–Vasiliev evades Coleman–Mandula because AdS₄
      has no S-matrix, and it is content (H7b).
    - What lies outside both lemmas is a frame or foliation that breaks diffeomorphism invariance, in a
      Lorentz-violating vacuum. That is H0b's own branch (BP l.812–813), CLOSED (data). There H7's theorems do not
      apply as stated either: their premises include Poincaré invariance and an S-matrix (RS l.1324–1330).
    - The record has the content of both lemmas in narrower forms, none of them propagated to the door table (§3.3,
      Remarks):
      - FD l.262, after its referee's item 5: "a non-Lorentz-commuting PS action on V needs a pointwise majorant, i.e.
        a frame field. That is H0b". The record stated this for every non-commuting action, with a reason (the zero
        centraliser) that covers only commuting ones. Lemma F supplies the missing step, from normalised to
        centralised;
      - for the soldering field: its vev "is Lorentz-invariant only if L -> sigma_0 rho(L)^{-1} sigma_0^{-1} is a
        homomorphism so(1,3) -> so(10), which is zero (LN Lemma 1); so Lorentz is broken (H0b, data)" (OA
        `working/G_work/G_report.txt` l.289–292), which Test FPS's Part V sharpened;
      - as a reframing: "a PS-charged spin-2 multiplet with PS on an internal index does not put PS on the metric's
        fibre V ...; PS acting on the Lorentz components of ANY spin-2 field, massive or not, is excluded by
        Coleman-Mandula ... So H7's real door is CM evasion (SUSY - K2; Lorentz breaking - H0b; no S-matrix)" (OA
        `working/G_work/G_report.txt` l.50–53, verdict "SOUND ... Nothing reopens", l.198). OA's NOTE carried only the
        corrected reason into the record (OA l.352–359);
      - for the graviton's own fibre:
        - H9N's gauge-plane argument for the observer's involution θ (`../door_h9_redundancy_2026-10-15/NOTE.md`
          l.174–177, refereed: "It is not one of the charged-graviton theorems (BDGH, Weinberg–Witten)");
        - design-report Fact 2(a) for Einstein–Hilbert-type gravity (`../design_report.md` l.29), which OA names as
          the H7-free exclusion (G_report l.190–192);
      - the old-ideas audit: "So 'PS acting on V' would also break Lorentz invariance, which is the zero centraliser
        seen from another side" (`../old_ideas_audit_2026-10-25/working/kill_audit_K1_killers.txt` l.206–208).
    - Against a pointwise action on V, the audit's three escapes from Coleman–Mandula fare as follows.
      - "No S-matrix" no longer helps: neither lemma uses one.
      - Supersymmetry does not change the bosonic fibre, and it leaves the graviton an R-singlet. Strict K2 with K3
        leaves only N = 8, which has no chiral matter (BP l.518; `../door_h8_unitary_reps_2026-10/NOTE.md`
        l.464–468).
      - Lorentz breaking is H0b, CLOSED (data). With diffeomorphism invariance kept and the frame a vector or a
        scalar time function, Lemma G closes it too.
  - **H7b: MODEL-BUILDING.** Given H0b (Lemma F), or for gauge spin-two fields given 𝒦 (Lemma G), any PS charge of
    spin-two fields sits on a species index and commutes with Lorentz. It is extra content in the separated reading,
    on no fibre (§3.5). Its rows:
    - **Massive.** σ's Fierz–Pauli branch is CLOSED (tested; Part V exact), for constant classical vevs and the
      positive internal metric. The towers are MODEL-BUILDING (FPS l.20–53; FD l.312–313) [R]. A second metric's
      massive combination is of this kind (§3.3).
    - **Higher-derivative.** With Feynman's prescription it is a ghost, which H0a excludes [A]. For a kinetic operator
      of degree two or more in □, the residues of the propagator sum to zero, so they cannot all have the healthy sign.
      - Its fakeon branch has not been tried for a PS-charged multiplet, as FD's REF2 7 said.
      - [A] That branch can do no better than the towers: given H0b its colour is a species index, and its mass is
        declared. So it is MODEL-BUILDING at best.
    - **Non-local.** The record's one candidate is Konstein–Vasiliev higher-spin gravity with matrix factors, graded
      "MODEL-BUILDING / CLOSED as a source of numbers" (CR l.724–741) [R], which the record counts as MODEL-BUILDING
      (BP l.861). It "evades Coleman–Mandula and Weinberg–Witten on AdS₄" (CR l.726–727), and it is rigid only
      unbroken.
    - So the row is MODEL-BUILDING. Two of its sub-rows are, the σ and Feynman branches are closed, and the [A] bound
      keeps the untested fakeon branch at MODEL-BUILDING at best. Without that bound the row would be UNTESTED
      (§3.6).
- **Which input could have moved.** Input (vii) is "the reading of the construction (a separate gauge bundle, with
  elementary gauge fields and declared kinetic terms; Remark~\ref{rem:elementary})" (RS l.2543–2544).
  - H4 would have derived the connection, and with it the whole of (vii), from the metric.
  - H7a would at most have removed the "separate gauge bundle" part. The kinetic terms stay declared unless NG-G1 opens
    (SPEC l.228), and H4's grade says it does not. Through ITL's horn 1 and FD's P1 it would have reached the Majorana
    vacuum, input (i).
  - H7b adds declared fields, so it cannot lower the count.
  - Neither door moves an input.
- **Counts, if accepted** (§8.3). H7's row splits, so the table has 33 rows: closed 19 (theorem 8, adding H7a; data 5,
  adding H4; tested 6); MODEL-BUILDING 9, adding H7b; OPEN-GENERIC 4; UNTESTED 1 (H10, low prior). If BP §3.2 item
  5's naturalness criterion is dropped: closed 18 (theorem 7) and OPEN-GENERIC 5. Two alternatives, from the referee:
  - if H7 is kept as one row graded by its content, MODEL-BUILDING: closed 18 (theorem 7, data 5, tested 6),
    MODEL-BUILDING 9, OPEN-GENERIC 4, UNTESTED 1, out of 32 rows;
  - if H7a rests on Lemma F alone, CLOSED (data), given H2, as H4 rests on H5: theorem 7 and data 6, the rest unchanged.
- **New here** [A]:
  - Lemma W;
  - Lemma F, with the step the record's majorant argument lacked;
  - Lemma G, which extends H9N's gauge-plane argument and design-report Fact 2(a) to the whole group, to any
    diffeomorphism-invariant dynamics, and to dynamical frames (checks G1, J0–J4);
  - the carry-over of H3N's Proposition 1(c) and C2 to H4. OA had noted the C2 point (G_report l.251–252).

  A by-product: NG-G2's physical step, `cor:separate`'s separation and ITL's horn 1 hold given 𝒦 (Lemma G), or given
  H0b and H2 (Lemma F), without BDGH or Weinberg–Witten. Using that in the restatement would be a paper edit, left to
  the author.

## 1. What the record says

### 1.1 The doors, and where each is used [R]

| item | the record's text or verdict | where |
|---|---|---|
| H4 | "(a) The rule has finite jet order and depends smoothly on the jets, or it is frame-associated (LN class B) and differentiable at the flat metric. (b) The structure group has finitely many components, or the lifted isometries act continuously. LN Theorem A needs only (b); Theorems C and D need (a)." | BP l.179–183 |
| H4's door | "[I] Dropping clause (a) leaves Theorem A in force ... Without differentiability at the flat metric there is no linear field strength at all, so H5 still fails. Dropping clause (b) is a different matter: a group with infinitely many components acting discontinuously. **Status: UNTESTED.**" | BP l.488–491 |
| H4 elsewhere | table row "non-smooth rules; wild groups \| not examined \| UNTESTED"; §3.2 item 2, "Clause (a) alone looks empty ... Clause (b) is unexamined"; §6 lists "H4's clause analysis" among the unchecked [I] steps | BP l.855, l.914–915, l.1080 |
| H4 in LN | (R) "has finite order r and depends smoothly on the jets"; "C and the general form of D use (R); class-B D uses differentiability at η. A (with G having finitely many components) and B use neither." | LN l.56–60, l.229–231 |
| H4 in H3N | Proposition 1 assumes differentiability at η, a tempered kernel, and Theorem A's hypothesis on G; "Rules that are not differentiable at the flat metric, and wild groups acting discontinuously, belong to H4, which stays UNTESTED." | H3N l.109–118, l.282–284 |
| H4 in LR | "non-regular (H4, untested)" among the negations of naturality | LR l.55 |
| H7 | BDGH, Weinberg–Witten, Coleman–Mandula | BP l.188–193 |
| H7 in BP | NG-G2: "Acting non-trivially on V in any other way, it acts non-trivially on the graviton polarisations, and H7 excludes that charged graviton"; H6's second way "CLOSED, given H7"; and through them the H6 row ("charged graviton, given H7"), the H15 row ("on the fibre's own spinor module the trace is the charged graviton, closed given H7"), §3.2's "H6, through H7's physical theorems" and §9.3's ITL residue "H7, for horn 1" | BP l.254–256, l.507–512, l.857, l.869, l.946, l.1351 |
| `cor:separate` | "If the Pati--Salam algebra acted on the fibre, it would act nontrivially on the graviton polarisations ... We therefore take the Pati--Salam bundle to be separate from the fibre." The proof cites BDGH, Weinberg–Witten and Coleman–Mandula: "These physical results, applied to the algebraic fact, are the reason for the separation." | RS l.1307–1333 |
| H7 in ITL | "Horn 1: the fibre's own spinor module. PS acts on C³² and must rotate the index a, that is, act on V. This is H6's second way ... CLOSED, given H7." Grade "Horn 1: CLOSED (theorem), given H7." | ITL l.298–301, l.68, l.340 |
| H7 in FD §7 | P1, "the sector acts on the graviton's own polarisation space ... a Pati–Salam action on V": "CLOSED, given H7" | FD l.197 |
| H7's sub-doors | PS on the observed graviton's fibre "CLOSED, given H7"; "The observer route H0b is the record's data closure for the frame-field part"; massive towers MODEL-BUILDING; σ CLOSED (tested; Part V exact) since 29 Oct; higher-derivative "UNTESTED (REF2 7) \| expected ghosts (Stelle-type)"; non-local "UNTESTED, with no candidate" | FD l.311–315 |
| the observer route | "a non-Lorentz-commuting PS action on V needs a pointwise majorant, i.e. a frame field. That is H0b, with `rem:observers`'s c₁ ≈ 2 × 10⁻⁹–6 × 10⁻⁶ against \|c₁ + c₃\| ≲ 10⁻¹⁵ (REF2 5)" | FD l.262 |
| CM and spin–flavour | "In the massive case the rest-frame V₊ (5 + 1 polarisations) makes PS a Gürsey–Radicati-type spin-flavour symmetry, which is exactly what Coleman–Mandula forbids." | FD l.292–293 |
| H7's Coleman–Mandula clause elsewhere | graviweak: the self-dual reading "would also make the internal su(2) factors rotate with the Lorentz group, which the Coleman--Mandula theorem excludes"; conformal symmetry: "Identifying part of it with spacetime symmetry violates Coleman–Mandula (H7) or gives the identified reading (NG-G2)"; design-report Fact 2(b): "a massless spin-2 particle carrying non-abelian charge, which flat-space soft theorems forbid" | GM l.1303–1305; RS l.1418–1419; `../so4_soldering_2026-10-12/REPORT.md` l.10–11, l.134–139; `../door_h8_unitary_reps_2026-10/NOTE.md` l.476–478; `../design_report.md` l.29 |
| Test FPS | "Every Lorentz-invariant vacuum has rank ≤ 1, so it cannot solder"; V1 "is the elementary fact that the only Lorentz-invariant symmetric tensor is η_μν"; "H7 stays UNTESTED through its higher-derivative and non-local rows" | FPS l.28, l.82, l.51–52 |
| OA | "the zero centraliser (NG-G2, given H7)" SOUND; "H7's stated reason ... does not bear on massive or higher-derivative PS-charged spin-2 multiplets" | OA l.40, l.352–359 |
| NC | "Untested doors: H4; H7 (model-building, FD §8); ..." | NC l.192 |
| the ST referee | "the single-field fourth-order spin-2 Gaussian has no local contour for theta >= pi/2 ...; an auxiliary massive spin-2 (ghost) formulation is not covered." It concerns the PS-neutral Weyl² mode and the contour question, not a PS-charged field. | ST `working/referee_report.txt` l.281–284; ST `NOTE.md` l.373–375 |
| CR §3.10 | "massless internally charged spin two: a candidate for H7's non-local row, which FD §8.4 lists 'UNTESTED, with no candidate'"; "K1 fails (no separated PS bundle); J9 (Λ > 0) fails for unbroken AdS₄; R5: nothing fixed survives the breaking"; "**Grade: MODEL-BUILDING / CLOSED as a source of numbers.**" Its proposed FD §8.4 line was not applied (CR l.26, l.1080–1082). | CR l.724–741 |
| CR §3.2 | one gravi-GUT coupling: "**Grade: CLOSED** [R + A]", on the MacDowell–Mansouri relation (g ~ 10⁻⁶⁰), R6 and K1, with "Coleman–Mandula is H7's content (FD §8.3)" | CR l.351–387 |

### 1.2 What the sweeps add [R, from `working/sweep_A_loop_rs.txt` and `working/sweep_B_notes.txt`]

- **Nothing grades H4.** Every H4-adjacent result assumes the regularity H4 drops: H3N's Proposition 1, canon's
  E2-NOREACH ("finite jet constructions", `canon/FOUNDATION_CONTRACT_v94.md` l.133) and Gate 603 ("finite-jet").
  Clause (b) has no hit at all (sweep A §1, §4.8).
- **H7 is a standing premise of the vacuum-bit loop.** Screen C7 fails "a charged graviton (BDGH, Weinberg-Witten,
  Coleman-Mandula; RS cor:separate)" (VBL `working/C_screens.txt` l.166–174), and l.315 lists "a massless, PS-neutral
  graviton (H7)" among the standing premises. The verdict class "identified reading only" exists because of it
  (X140, VBL `working/B_closed_register.txt` l.340–341; RS l.2335–2336). No loop verdict depends on H7 alone
  (LEDGER l.30, l.32: C7 is an "also fails").
- **Graviweak.** The record's graviweak closure has two legs: a complexification leg, independent of H7 (RS
  l.1418–1419; LN Prop. E), and a Coleman–Mandula leg (GM l.1303–1307). Nesti–Percacci's claim to avoid
  Coleman–Mandula was read in abstract only (`gauge_metric_paper/submission_draft_2026-10-21/CHANGES.md` l.217–218).
- **Higher-derivative and non-local spin two** appear in scope only for the neutral graviton: SPEC R6 and the
  gauge-metric extension's Theorem D (BGKM's single form factor), the Chamseddine–Mukhanov Stelle ghost, and QG-I's
  neutral fakeon (sweep A §2.2–§2.3).
- **The notes (sweep B).**
  - H4 appears only as a label in counts and lists. The audit's G report names it as the gap in the claim that three
    theorems close every metric origin: "LN covers regular rules only (H4 untested), and the centraliser's physical
    step needs H7" (OA `working/G_work/G_report.txt` l.134–137).
  - The same report checked Theorem A's finite-components argument [A]: SOUND, "Scope stated correctly (regular or
    class-B rules; Minkowski premise; LN sec.4)" (l.235–240).
  - On C2 it says: "Q2's condition C2 ("own quanta") fails "by definition" for every functional of the metric ...,
    which would equally close NG-G1's local door; the decision rests in practice on C1 and C3" (l.251–252).
  - The GU audit, exploratory, unrefereed and uncommitted (`../gu_audit_2026-10-26/NOTE.md` l.6–7), reads the
    gauge–Higgs version of Geometric Unity as giving a PS-charged spin-2 multiplet, and writes "Either way it is
    closed" (l.47–49). That is not a record grade.
  - The higher-derivative sector that R6 allows "drops one of H7's premises, BDGH's 'at most two derivatives', but
    only for the neutral graviton", so "H7 therefore stays UNTESTED" (`../qg_bundle_scoping_2026-10/NOTE.md`
    l.434–442).
  - On Maldacena's boundary-condition removal of conformal gravity's ghost: "It is specific to the spacetime Weyl^2
    action and has no internal-multiplet analogue" (`../constraint_sector_2026-10-27/working/B_literature.txt`
    l.103–111) [L-memory there].
  - The record has PS-charged massive spin-two Kaluza–Klein towers in two cases.
    - On the declared Riemannian S⁵ × S³, inside a line closed for other reasons: "Spin 2: non-constant functions,
      Casimir masses" (`../../RESULTS_2026-09-27_kk_thresholds.md` l.71;
      `../../RESULTS_2026-09-27_flux_vacuum_stability.md` l.116). That they are healthy and PS-charged is sweep B's
      reading [R + I].
    - Tachyonic on the bundle's own (5,3) class: Test KS, EXIT S.
  - The design report's Fact 2 has two parts (`../design_report.md` l.29).
    - (a): "If gravity is Einstein–Hilbert ..., that action is not invariant under a pointwise colour rotation of δg,
      so K cannot be a gauge symmetry acting on V". OA names it as the H7-free exclusion for Einstein–Hilbert-type
      gravity (G_report l.190–192).
    - (b): with K on V and gravity K-covariant, "one has a massless spin-2 particle carrying non-abelian charge, which
      flat-space soft theorems forbid (Weinberg 1964; Porrati, Phys. Rev. D 78, 065016 (2008) ...)".
    - The old-ideas audit: "Escapes from that theorem need higher-spin towers or non-flat backgrounds, which are not
      on the table" (`../old_ideas_audit_2026-10-25/working/kill_audit_K1_killers.txt` l.200–206).
  - The audit also found that "Choosing K (a maximal compact of SO(6,4)) needs an observer polarisation ... So 'PS
    acting on V' would also break Lorentz invariance, which is the zero centraliser seen from another side" (same
    file, l.206–208).
  - On so(4) soldering: "It does not close a theory in which the observer field u is dynamical, as in Einstein-aether
    or the record's framed-observer reading" (`../so4_soldering_2026-10-12/REPORT.md` l.142–145). That corner is
    H0b's.

## 2. Door H4: regularity

### 2.1 What dropping it would have to deliver

- Target Tg through NG-G1: a Pati–Salam connection built from the metric alone by a natural rule (H3) that is not
  regular, with propagating gauge bosons of nonzero linear field strength around Minkowski space (H5; BP l.147–148).
- If one existed, input (vii) would fall: the bundle and the connection, kinetic terms included, would come from the
  metric. Nothing else in (i)–(vii) is touched.

### 2.2 Clause (a): rules that are not regular

- **Differentiable at the flat metric, of infinite order or outside class B** [R]. "Differentiable at η" means
  H3N's (P2) and (P3): a first variation that is linear and continuous with a tempered kernel, and equivariant under
  Poincaré and linearised diffeomorphisms up to gauge (H3N l.113–118).
  - H3 keeps open-embedding functoriality, so the rule is local (BP l.177–178).
  - Apply Peetre to the linear field strength F⁽¹⁾, which is gauge-invariant; A⁽¹⁾ is defined only up to gauge. F⁽¹⁾
    is linear and does not enlarge supports, so it is a differential operator with constant coefficients (Peetre, the
    step LN uses at l.185, needs linearity and support non-increase, not continuity). Its Fourier multiplier is
    polynomial: continuous and tempered.
  - H3N's Proposition 1(c) then gives F⁽¹⁾ = 0: "For continuous multipliers (polynomial ones are the local rules),
    a·k² = 0 forces a = 0, so F⁽¹⁾ = 0. This needs neither (R) nor class B, so local non-regular rules that are
    differentiable at η are covered too, which is H4's clause (a)" (H3N l.176–178).
- **Not differentiable at the flat metric** [R + A]. This bucket holds every rule outside Proposition 1:
  - no first variation at η;
  - a first variation along lines that is non-linear (homogeneous of degree one, say);
  - a linear first variation that is discontinuous, or that fails (P3), since the linearised-diffeomorphism step
    differentiates along the curves
    φ*_{εξ}(η + εh), not only along lines (LN l.183);
  - with H3 dropped as well, a non-local rule that is differentiable at η but whose F⁽¹⁾ has a non-tempered kernel.
    Peetre does not reach it, and Proposition 1 does not take it (H3N l.114–115, l.282).

  For all of them:
  - Theorem A needs only (b) (LN l.230–231), and Lemma W supplies (b) when the group is wild, so the connection is
    still trivial on Minkowski space.
  - In the first two cases F has no linear term around Minkowski, and H5 asks for one (BP l.184–185; LN l.111–112).
    That is BP's own [I] step (BP l.489–490). In the last two it has one, which Proposition 1 does not reach.
  - The physical reason does not need differentiability. A metric-natural connection is a functional of the metric,
    with no Cauchy data of its own, so it has no quanta: no gluon jets, no W or Z resonances. That is H3N's condition
    C2, "a necessary property of an observed Standard Model gauge boson", which "fails by definition, for every
    functional of the metric, local or not" (H3N l.75, l.232–236).
  - So this sub-case closes by definition. The audit saw that C2 "would equally close NG-G1's local door", and that
    for H3 "the decision rests in practice on C1 and C3" (OA `working/G_work/G_report.txt` l.251–252). Here C1 (a
    static field) and C3 (the full algebra) cannot be evaluated, since there is no linearisation. What carries the
    sub-case is H5's own wording, a nonzero linear field strength, together with C2.
  - The GU audit makes the same point by counting: "anything fixed by g has at most 2 polarisations"
    (`../gu_audit_2026-10-26/working/A_manuscript.txt` l.283–284) [R; exploratory, unrefereed and uncommitted].
- **Clause (a) gives (b)'s continuity** [A].
  - Under (R) the bundle over the jet space is smooth and SO₀(1,n−1)-equivariant, so the stabiliser of a jet acts
    continuously on its fibre (LN l.57–60).
  - In class B the isometries act through their natural lift to frames (LN l.61–62), which is continuous.
  - So (b) can fail only where (a) fails. In that whole region Lemma W (§2.3) removes the need for (b), for every
    structure group with a positive Yang–Mills term invariant under the whole group.

### 2.3 Clause (b): wild structure groups (Lemma W)

**Lemma W** [A]. Let ω be a metric-natural connection (LN §1) with structure group G. Make no assumption on the
number of components of G or on the continuity of the lifted isometries. Suppose:
- (W) the adjoint image Ad(G) ⊂ GL(𝔤) preserves a positive-definite inner product on 𝔤.

(W) says exactly that 𝔤 carries a positive-definite form invariant under the whole structure group: that a positive
Yang–Mills term invariant under G exists, which H0a asks of a gauge field.
- (W) holds automatically when 𝔤 is compact semisimple, since Ad(G) ⊂ Aut(𝔤) preserves minus the Killing form. That
  covers su(4), su(2)_L, su(2)_R and their sum.
- When 𝔤 is compact semisimple plus a centre of dimension at most one, for instance u(1)_{B−L} on its own, (W) can be
  dropped (step 2). A group with Lie algebra u(1) can fail (W), if a component acts on it by a scaling other than ±1;
  this variant covers it.

Then, on Minkowski, de Sitter and universal anti-de Sitter space (n ≥ 3):
- ω is flat;
- P ≅ X × G, with ω the product connection;
- each isometry h acts on P by (x, g) ↦ (hx, c(h)g), with c(h) in the centraliser of G₀ in G, so it acts trivially
  on 𝔤.

On every spacetime locally isometric to one of them, ω is flat. This is LN Theorem A's conclusion, "P ≅ X × G and ω is
the product connection" (LN l.78–79), together with the triviality of the isotropy action that LN's proof gives (LN
l.139–151) and that H3N's (P1) states as "the isometries act trivially on the fibres" (H3N l.110–111). Here that
triviality is weakened to "act through elements that commute with G₀".

*Proof.*
1. Fix o ∈ X, with isotropy group K (connected, Lie algebra so(1,n−1)), and p ∈ P_o. Functoriality gives a homomorphism
   ρ: K → G with k̃p = p·ρ(k) (LN l.134–137). It is an abstract homomorphism: no continuity is used.
2. **Ad ∘ ρ is trivial.**
   - Let u ∈ K be a null rotation. For every m ≥ 1 a boost b conjugates u to u^m (LN l.141–142). So M = Ad(ρ(u)) is
     conjugate in GL(𝔤) to M^m for every m ≥ 1.
   - By (W), M is orthogonal for some positive-definite form. It is diagonalisable over ℂ with unimodular eigenvalues,
     and its eigenvalue multiset equals that of M^m for every m.
   - An eigenvalue that is not a root of unity has infinitely many distinct powers, which a finite multiset cannot
     hold. So every eigenvalue is a root of unity. With m the least common multiple of their orders, M^m has every
     eigenvalue 1, hence so does M, and M = 1 since it is diagonalisable.
   - Null rotations generate K, so Ad ∘ ρ = 1.
   - Without (W), for 𝔤 = 𝔤_ss ⊕ 𝔷 with dim 𝔷 ≤ 1: Aut(𝔤) = Aut(𝔤_ss) × GL(𝔷). The first factor preserves minus the
     Killing form, so the argument above applies to it. The second is abelian (ℝ*), and K is perfect, so every
     homomorphism K → ℝ* is trivial.
3. **The curvature vanishes.** Each k̃ preserves ω, hence its curvature Ω. Equivariance then gives, for X, Y ∈ T_oX,
   F_p(X, Y) = Ad(ρ(k)⁻¹) F_p(kX, kY) = F_p(kX, kY). So F_p lies in (Λ²T*_oX)^K ⊗ 𝔤, which is 0 (LN K3b, l.283).
   The lifts of the transitive isometry group preserve Ω, so Ω ≡ 0.
4. **Triviality.** X is simply connected and ω is flat, so P ≅ X × G with ω the product connection. A lift preserves
   the product connection, so it maps horizontal leaves to horizontal leaves: h̃(x, g) = (hx, c(h)g), with c(h) ∈ G
   constant on the connected X.
   - c is a homomorphism. The isotropy groups at all points generate the connected isometry group, so step 2 gives
     Ad ∘ c = 1: c(h) commutes with G₀.
5. **Locally isometric spacetimes.** Apply step 3 through isometric embeddings of small balls, as LN does (l.158–159),
   using H3's open-embedding clause. ∎

**Consequences.**
- **Clause (b) is redundant for every healthy structure group.** Theorem A's flatness and triviality hold for every
  structure group that satisfies (W), or whose Lie algebra is compact semisimple plus a centre of dimension at most
  one, whatever its components and its lift. That includes every group with Lie algebra su(4), su(2), their sum, or
  u(1).
- **Proposition 1 covers wild groups.** H3N's Proposition 1 uses its hypothesis (P1) only through A_η = 0 and "The
  Lorentz group acts trivially on 𝔤", and its step 1 "holds whatever the lift of the isometries to the bundle"
  (H3N l.127–132). Lemma W supplies both. So for a wild group, a rule differentiable at η still has at most two
  fixed Lie-algebra directions, none static, and a local one has F⁽¹⁾ = 0.
- **Outside the target** [A]. An abelian 𝔤 of dimension two or more can fail (W). An example is ℝ⁶ with a component
  group that acts on it as the Lorentz adjoint, carrying the discrete topology. Such a G has no positive-definite
  Ad(G)-invariant form, so a G-invariant Yang–Mills term is indefinite or absent: H0a fails, as in NG-G3. It is not a
  Pati–Salam factor either. So for groups outside (W) and its variant, H4's grade uses H0a.

### 2.4 Concrete constructions

- **In the record: none.** The metric-built objects the record has are regular:
  - LN §4's composites A = Σᵢ Xᵢ dIᵢ, whose field strength is quadratic in curvature (LN l.208–212);
  - H3N's Proposition 2, the light-cone rule on a restricted domain, which is differentiable at η (H3N l.189–205).
- **In the literature.**
  - The record already cites these: "Every natural bundle has finite order (Palais–Terng 1977; Epstein–Thurston 1979;
    KMS Theorem 22.1)" (`../specialness_audit_2026-10-25/NOTE.md` l.644–645). Its working file adds "20.7: every
    bundle functor on FM_m is regular (Epstein-Thurston)" (`../specialness_audit_2026-10-25/working/
    naturality_literature.txt` l.16–19). [R; L through KMS, refereed there.]
  - A web search on 3 Nov found secondary sources that agree. Palais–Terng, Topology 16 (1977) 271–277, give finite
    order. Epstein–Thurston, Proc. London Math. Soc. 38 (1979) 219–236 (the pages the record gives,
    `../specialness_audit_2026-10-25/working/naturality_literature.txt` l.35), show regularity follows from the other axioms
    when the fibre has a countable basis, as Mikulski (1984) reports it [L, secondary].
  - Both concern bundle functors on the diffeomorphism category, not metric-natural rules or their structure groups.
    So they do not close H4 by themselves. They do say that non-regularity is not a known mechanism there either.
    Sweep B found no Peetre-type or automatic-continuity result in the notes beyond LN's own use of Peetre (LN l.185,
    l.261).
- [I] A non-regular local rule must still give a smooth connection for every smooth metric. A pointwise non-smooth
  function of the jets, such as |K|^{1/4} of the Kretschmann scalar, is not smooth on the zero set of K, so it fails
  that. A rule has to be smooth for each metric and still not differentiable at the flat jet. None is known here, and
  none is needed, since C2 covers every rule.

### 2.5 Grade

**H4: CLOSED (data), given 𝒦.**
- As with H3's non-local rules (BP l.854), the door reduces to H5. ~~H5 is data for SU(3)_c and SU(2)_L,~~ and through LR
  parity (𝒦3) and the Pati–Salam phase a premise for SU(2)_R and B−L (H3N l.100–105; BP l.956–958).
  [Corrected 13 Nov 2026 after the S5 referee read: the corollary needs a no-composites premise. For SU(3)_c and
  SU(2)_L, H5 is a reading of data plus the assumption that the gauge bosons are not composites or bound states of
  metric fluctuations (field strength starting at second order in h), not data alone; LN Corollary F also needs the
  structure-group hypothesis of LN Theorem A or Lemma W (§2.3). See
  standalone_papers/S5_naturality/REFEREE_S5_2026-11-13.txt, M1.]
- The steps:
  - differentiable at η, in the sense of H3N's (P2) and (P3): Proposition 1(c) [R, refereed];
  - wild groups: Lemma W [A, refereed here];
  - every rule outside Proposition 1 (§2.2: no first variation; a non-linear one; a linear one that is discontinuous or fails (P3); or a
    non-local rule with a non-tempered kernel): C2, with no linear field strength in the first two cases [R;
    definitional, H3N l.75–76]. This sub-case closes by definition, with no informative criterion available (§2.2).
- What would reopen it (§5): a gap in Lemma W, or a decision that a definitional closure does not count for the
  non-differentiable sub-case.

## 3. Door H7: the spin-two premises

### 3.1 What H7 is used for

- BP defines it as the three spin-two no-go theorems of `cor:separate` (BP l.188–193). The restatement states their
  conditions in the proof (RS l.1324–1330). For BDGH: massless, local, Poincaré-invariant, at most two derivatives,
  and a ghost-free Pauli–Fierz free limit. For Weinberg–Witten: massless, with a Lorentz-covariant conserved current.
  For Coleman–Mandula: an S-matrix.
- Its uses in the record (§1.1) are of two kinds.
- **Pati–Salam on the metric's fibre V.** Four uses:
  - NG-G2's "any other way" step and H6's second way (BP l.254–256, l.507–512), carried into BP's H6 row (l.857),
    H15 row (l.869) and §3.2 (l.946);
  - `cor:separate` itself (RS l.1307–1333). Through it come K1's "the bundle is separate from the fibre" (SPEC
    l.69–70), the "separate gauge bundle" of input (vii), and the vacuum-bit loop's screen C7 and standing premise
    (§1.2);
  - ITL's horn 1 (ITL l.298–301), with ITL's residue "H7, for horn 1" (BP l.1351);
  - FD §7's pointer P1 (FD l.197, l.207–211).

  Horn 1 acts on the fibre's spinor module. It reduces to V when Pati–Salam acts compatibly with the Clifford module.
  That is ITL's dichotomy premise (ITL l.293–297), and the record states it: "Any gauge action on S(V) compatible with
  the Clifford module structure that the finite Dirac operator uses ... is induced from spin(6,4) and therefore acts on
  V itself" (`../../RESULTS_2026-09-22_a6_curvature_splitting.md` l.121–125). An action on S(V) that does not
  normalise the Γ^a is outside this note, as it is outside ITL's dichotomy.
- **Coleman–Mandula against internal–spacetime identifications, and the soft theorems.** These put no PS action on V:
  - graviweak: the self-dual reading "would also make the internal su(2) factors rotate with the Lorentz group, which
    the Coleman--Mandula theorem excludes" (GM l.1303–1305). The same point is made in RS l.1418–1419,
    `../so4_soldering_2026-10-12/REPORT.md` l.10–11 and l.134–139, and
    `../gauge_bundle_mechanisms_2026-10-14/working/A_intrinsic.txt` l.48–49 ("graviweak colours spacetime spinors");
  - conformal symmetry: "Identifying part of it with spacetime symmetry violates Coleman–Mandula (H7) or gives the
    identified reading (NG-G2)" (`../door_h8_unitary_reps_2026-10/NOTE.md` l.476–478);
  - design-report Fact 2(b): with K on V and gravity K-covariant, "one has a massless spin-2 particle carrying
    non-abelian charge, which flat-space soft theorems forbid" (`../design_report.md` l.29).

### 3.2 What dropping it would have to deliver

- **For Tg.** Pati–Salam acting on V, so that the gauge group is the fibre's own compact frame group: the identified
  reading.
  - Input (vii) would lose its "separate gauge bundle" part.
  - Its "elementary gauge fields and declared kinetic terms" would stay. J1 says it "Would replace the declared
    kinetic terms of input (vii). The separate bundle itself is kept (K1)" (SPEC l.228). Replacing the kinetic terms
    is NG-G1's job, and §2 closes H4.
- **For Tv.** ITL's horn 1, a Y¹⁴ trace on the fibre's own spinor module that sees the vacuum bit, would reach the
  Majorana vacuum, input (i).
- **For the sector question.** FD's P1, a sector weight that sees how a sector acts on gravity's polarisation space
  (FD l.171–176, l.197), would reach the declared sector, again input (i).
- **Through the Coleman–Mandula uses.** Graviweak would identify a weak su(2) with a Lorentz factor, and the conformal
  reading would identify part of so(6,4) with spacetime symmetry. Either ties internal to spacetime symmetry, which
  is the identified reading by another road.
- **As content (H7b).** PS-charged spin-two fields: massive, higher-derivative or non-local multiplets. They would be
  declared fields with declared couplings, so at best they move no input.

### 3.3 Lemma F, Lemma G and the frames

**Lemma F** [A; checks F1–F4].
- (i) Let H be a connected compact Lie group and π: H → GL(V) a non-trivial continuous linear action on the fibre
  V = Sym²(T*ₓX). Then π(H) is not normalised by ρ_V(SO₀(1,3)): some Lorentz transformation moves it.
- (ii) Let a gauge group G with compact identity component G₀ act on V at x through a continuous π_x: G → GL(V), which
  may depend on other fields, covariantly:
  - a gauge transformation leaves π_x unchanged or changes it by an inner automorphism of G, so either way it leaves
    the image π_x(G₀) unchanged;
  - a Lorentz transformation Λ at x changes π_x to ρ_V(Λ) π_x ρ_V(Λ)⁻¹.

  If the dynamics and a classical vacuum, one with a c-number π_x, are Lorentz-invariant (H0b), up to gauge
  transformations, then G₀ acts trivially on V in the vacuum.

*Proof of (i).*
- Suppose every ρ_V(Λ) normalises π(H). Then conjugation is a continuous action of the connected group SO₀(1,3) on the
  compact connected group π(H) by automorphisms.
- It fixes the identity component of the centre, a torus, because a torus's automorphism group is discrete.
- On the derived group, which is compact semisimple and characteristic, it acts through Aut₀ = Inn, a compact group.
  By LN Lemma 1 in its group form (LN l.71–73), that action is trivial.
- So ρ_V(SO₀(1,3)) centralises π(H), and the Lie algebra of π(H) lies in the commutant of ρ_V(so(1,3)) in gl(V).
- That commutant is span{P₁, P₉}, where P₁ and P₉ are the projectors onto the trace line and the traceless 9 (checks
  F1 and F2; BP l.499–500, "in gl(V) it is abelian"). It has dimension 2 over ℂ as well (the referee's R1), so the 9
  is absolutely irreducible and leaves no room for a compact U(1).
- The group it generates is {e^a P₁ + e^b P₉}, isomorphic to ℝ², whose only compact connected subgroup is trivial. So
  π is trivial. ∎

*Proof of (ii).*
- The image π_x(G₀) is gauge-invariant and Lorentz-covariant.
- In a vacuum invariant under Lorentz up to gauge, the image therefore satisfies ρ_V(Λ) π_x(G₀) ρ_V(Λ)⁻¹ = π_x(G₀) for
  every Λ. A compensating gauge transformation does not move the image.
- By (i), π_x is trivial on G₀. ∎

*Scope* [A; the referee's S2 and m21].
- **Continuity.** (i) needs π continuous. An abstract homomorphism from a compact Lie group into GL(V) can be
  discontinuous, through a wild automorphism of ℂ. A gauge action is continuous.
- **Classical vacua.** (ii) needs a c-number π_x in the vacuum. That covers a condensate's expectation value when it
  defines π_x, but not a disordered phase with no fixed homomorphism.
- **Non-linear realisations** on the fibre of metrics GL(4)/O(1,3) are covered.
  - A compact connected group normalised by Lorentz is centralised by it, by the argument of (i), so it preserves the
    Lorentz-fixed ray {cη}.
  - A compact connected group acting on a ray is trivial, so it fixes η.
  - By Bochner's linearisation, its action near η is its isotropy representation on V, which is the linear case.
  - A compact group acting trivially on an open set of a connected manifold acts trivially.
- **Compactness of G₀, not H2.** H2 is a statement about the gauge algebra (BP l.172–173).
  - For semisimple Pati–Salam, G₀ is compact by Weyl's theorem, so the hypothesis holds.
  - For an abelian factor whose group is ℝ^k, compactness is an extra hypothesis, and an essential one. The dilatation
    exp(t P₁) commutes with ρ_V(SO₀(1,3)) and acts non-trivially (the referee's R6). The square-zero maps
    X_A(h) = ⟨A, h⟩η, with A traceless, span a nine-dimensional abelian algebra that ρ_V(so(1,3)) normalises without
    centralising it (R8).
  - Such actions are excluded by compactness or by H0a, not by H2.
- **Components.** (ii) is proved for G₀. Discrete components can act through the finite group {±P₁ ± P₉} in the
  commutant. Pati–Salam is connected.
- **Broken factors.** "Broken or not" holds when π_x is a homomorphism of G at the vacuum, that is, a linear
  realisation. For a non-linear (CCWZ) realisation, apply (ii) to the unbroken subgroup: the broken generators act
  through its compensators.
- **Covariance.** If gauge transformations act on V through π_x itself, the composition law forces π_x to be
  gauge-invariant. The inner-automorphism form arises when π_x is induced through a field that carries the PS index,
  as π_x = σ D σ⁻¹ does in the soldering. The image is invariant either way.

**Lemma G** (H9N's gauge-plane argument and design-report Fact 2(a), for the whole group and any
diffeomorphism-invariant dynamics) [A; checks G1–G4; the referee's R3, R3b and rc3 T1–T3].
- *Hypothesis (G).* The theory's local symmetries that shift the metric fluctuation h are those of one of:
  - Diff, h → h + ∂ ⊙ ξ, with pure-gauge planes N_k = {k ⊙ ξ};
  - TDiff (unimodular gravity), the same with ⟨∂, ξ⟩ = 0, with planes T_k = {k ⊙ ξ : ⟨k, ξ⟩ = 0};
  - WTDiff, TDiff together with Weyl shifts h → h + 2σ η, with planes T_k ⊕ ℝη;
  - Diff × Weyl, with planes N_k ⊕ ℝη.
- *Statement.* Let a connected compact group H act linearly and pointwise on h, as a symmetry. Then H acts trivially on
  V. Lorentz invariance of the vacuum is not used.
- *Proof.*
  - Let X be the image on h of an element of Lie(H). Its commutator with a gauge transformation of local parameter is
    a field-independent shift of h, again with an arbitrary local parameter. So it is a local symmetry. A
    field-independent shift is not a trivial symmetry, so by (G) it is one of the theory's gauge transformations. In
    Fourier space X therefore maps every pure-gauge plane into itself.
  - For Diff the maps that do are the scalars. Check G1 finds the common stabiliser in gl(V) of twelve null planes to
    be the scalars, and the referee's R3b finds the same for eleven off-shell planes alone.
  - For TDiff, WTDiff and Diff × Weyl the common stabiliser is 11-dimensional and solvable (derived series 11, 9, 0),
    and every basis element has only real eigenvalues, exactly (checks G2–G4; the referee's rc3 T1–T3, with other
    covectors). By Lie's theorem every element then has only real eigenvalues.
  - An element of a compact subalgebra is semisimple with imaginary eigenvalues, so in either case the Lie algebra of
    H acts as 0, and H acts trivially. ∎
- *(G) given 𝒦* [A; R].
  - 𝒦1 makes the pure-gauge planes of light-like waves G₋½-null (BP l.129–131). N_k is maximal isotropic, since its
    dimension, 4, is the Witt index of the (6,4) form. So no G₋½-null plane larger than N_k contains it, and with full
    Diff the planes of light-like waves are exactly the N_k.
  - The record also admits outer theories whose gravity is unimodular (TDiff) or Weyl-transverse (WTDiff). They keep 𝒦
    only by declaring the sign: such a theory "loses the gauge reason for λ < −¼, and must declare the sign" (SPEC
    l.81–90). Their planes are the smaller T_k, or T_k ⊕ ℝη, which G2 and G3 cover.
  - "Diff × Weyl has no solution" (SPEC l.83–84). Indeed G₋½(η, η) = −4, so the planes N_k ⊕ ℝη are not G₋½-null, and
    Diff × Weyl is outside 𝒦. G4 covers it anyway.
  - So, given 𝒦, (G) holds for every gauge structure the record considers.
- *Breaking.* H need not be unbroken. Lorentz-scalar vevs leave the joint planes N_k ⊕ 0, so the argument applies to
  the whole group. A vector vev is the frame case below.
- *Scope.*
  - A massive spin-two field has no gauge planes, so Lemma G does not reach it. Lemma F does, given H0b and a compact
    G₀.
  - Nor does Lemma G constrain an action on a combination of fields that every gauge transformation leaves fixed. A
    second metric f is shifted by diffeomorphisms as h is, so h − f is gauge-invariant. The joint planes
    {(k ⊙ ξ, k ⊙ ξ)} then let a compact group act on h through h − f (check B1; the referee's rc3 T4). The frames
    paragraph below takes this case up.
- *Precedents.*
  - H9N gave the argument for the observer's involution θ, which lies in K: "θ ∈ PS would have to preserve every gauge
    plane N_k. The stabiliser of one gauge plane is a parabolic subgroup with Levi factor GL(4) × SO(2), not K (MR §7)
    ... It is not one of the charged-graviton theorems (BDGH, Weinberg–Witten)" (H9N l.174–177; MR l.284–285).
  - Design-report Fact 2(a) gave it for Einstein–Hilbert-type gravity: "that action is not invariant under a pointwise
    colour rotation of δg, so K cannot be a gauge symmetry acting on V" (`../design_report.md` l.29).
  - The old-ideas audit named "the linearised-diffeomorphism argument" as one of the two clauses that carry the
    charged-graviton fact's weight, with BDGH the other, and Weinberg–Witten neither
    (`../old_ideas_audit_2026-10-25/working/kill_audit_K1_killers.txt` l.200–204).
  - Lemma G covers every embedding of a compact group in gl(V), the gl(V) embeddings of FD l.295–297 included, and any
    dynamics with (G).

**Frames: the joint gauge planes** [C: checks J0–J4 and B1; the referee's R7, rc2 and rc3 T4–T5, by independent codes
with other covectors].
- With a dynamical frame field that diffeomorphisms move, the pure-gauge planes are joint planes of h and the frame,
  and Lemma G's condition is on them.
- **A vector frame u^μ** (Einstein–aether type), linearised around a constant timelike u. A diffeomorphism also shifts
  δu^μ = −(u·k) η^{μν} ξ_ν, so J_k = {(k ⊙ ξ, −(u·k) η⁻¹ξ)} ⊂ V ⊕ ℝ⁴.
  - J0: the J_k span a 13-dimensional subspace, annihilated by the gauge-invariant δ(g(u, u)).
  - J1: a group acting on h and on the frame separately preserves every J_k only as (c 1_V, c 1_4).
  - J2: one acting on h alone, with the frame PS-neutral, preserves them only as 0. That is the identified reading,
    where PS is the stabiliser of the majorant the frame defines.
  - For separate actions this already follows from G1, whatever the extra fields: J_k projects onto N_k.
  - J3: if the action may mix h with δu, the common stabiliser in gl(V ⊕ ℝ⁴) is 19-dimensional and solvable (derived
    series 19, 16, 9, 0), and every basis element has only real eigenvalues, exactly. By Lie's theorem every element
    then has only real eigenvalues, so the algebra contains no non-zero element of a compact subalgebra. (The
    referee's rc2 tested this numerically on random elements; with the exact basis spectra and Lie's theorem it is
    exact.)
  - A covector frame g_{μν}u^ν is a pointwise linear change of variables, so J3 covers it too.
- **A scalar time function T** (a khronon, a dynamical foliation), linearised around T = x⁰. Here δT = −ξ₀, so the
  planes {(k ⊙ ξ, iξ₀)} are complex. J4: the real maps of V ⊕ ℝ that preserve them, mixing allowed, are the scalars.
  The referee's rc3 T5 finds the same with the planes realified.
- So a compact connected group acting pointwise and linearly on h and a vector frame or a scalar time function, as a
  symmetry of a diffeomorphism-invariant theory, acts trivially. This needs neither FD §8.3's matter premise (P) nor
  H7.
- **A second metric f, or any field shifted as h is** (check B1). The joint planes do not exclude a compact group that
  acts on h through h − f. That case closes in three other ways [A; the referee's round-2 M2]:
  - if h − f has an Einstein–Hilbert-type kinetic form, the form's kernel at off-shell k is N_k, so G1 and R3b give a
    scalar on it, as in Fact 2(a);
  - if it has a Fierz–Pauli form, no element of gl(V) preserves that form at its four momenta (FPS l.87–88);
  - in a Lorentz-invariant vacuum, Lemma F's argument puts any charge on the species index of the massive combinations
    (§3.5).

  What remains needs H0b dropped and a kinetic term for the massive combination that is neither Einstein–Hilbert nor
  Fierz–Pauli and depends on the frame. That is PS-charged massive spin two, H7b's content. The massless combination
  h + f stays neutral.
- Not computed: mixing actions with other frame fields (a tetrad, several vectors). Separate actions are covered by G1.

**Remarks.**
- **Record precedents.** Each of the following is a narrower form of Lemma F or Lemma G, and none reached the door
  table:
  - FD's observer row (FD l.262), from its referee's item 5: "Any PS action on V that does not commute with Lorentz
    needs a pointwise majorant ... because the centraliser is zero (prop:centraliser)"
    (`../framework_design_2026-10-26/working/referee.txt` l.129–130). The zero centraliser excludes only actions that
    commute with Lorentz, so the record asserted the general statement without its middle step. Lemma F(i) supplies
    it: normalised implies centralised;
  - OA's working arguments G6, for the soldering's σ (G_report l.289–292), and G2, "H7's real door is CM evasion"
    (G_report l.50–53);
  - H9N's gauge-plane argument (H9N l.174–177), and design-report Fact 2(a) (`../design_report.md` l.29), which OA
    names as the H7-free exclusion for Einstein–Hilbert-type gravity (G_report l.190–192);
  - the old-ideas audit's "Choosing K (a maximal compact of SO(6,4)) needs an observer polarisation ... So 'PS acting
    on V' would also break Lorentz invariance, which is the zero centraliser seen from another side"
    (`../old_ideas_audit_2026-10-25/working/kill_audit_K1_killers.txt` l.206–208), the closest prior wording of
    Lemma F(i).
- **The record's majorant row is the special case.** For an action inside so(V, G_λ), π(H) lies in the maximal compact
  subgroup fixed by a majorant. The commutant in so(V, G_{−1/2}) is 0 (check F3, `prop:centraliser`).
- **Test FPS's Part V is an instance** of Lemma F, within FPS's own scope: "constant classical vevs and the positive
  internal metric δ_AB. Condensate vacua are not covered" (FPS l.25; BP l.527–529).
  - "The only Lorentz-invariant symmetric tensor is η_μν, so ⟨σ^A_μν⟩ = T^A η_μν" (FPS l.82), and "Every
    Lorentz-invariant vacuum has rank ≤ 1, so it cannot solder" (FPS l.28; also l.96). So the soldering cannot keep both
    Lorentz invariance and a PS action on V.
  - FPS also found that no element of gl(V) preserves the Fierz–Pauli form at its four momenta (FPS l.87–88).
- **Compensators from a larger group.** A gauge transformation that could move the image would come from a larger
  group acting on V. If that group is compact, (ii) applies to it. If not, it is H2's door: gauged SO(6,4) has ghosts
  (BP l.437–441, NG-G3).
- **Frames from the metric or from matter.** Frames built from curvature give nothing in the flat vacuum: "the Ricci
  eigenvector supplies a time direction only in non-vacuum regions" (BP l.447–448). A frame from a matter field, such
  as a timelike vector condensate, is H0b's (BP l.812–821; CGB row 9). If it transforms as a vector under
  diffeomorphisms, checks J0–J3 cover it as well.
- **Precedent** [L: citations checked by web search on 3 Nov; their content is not used]. (i) is elementary. It is
  the finite-dimensional kind of statement that preceded Coleman–Mandula: McGlinn, Phys. Rev. Lett. 12 (1964) 467;
  O'Raifeartaigh, Phys. Rev. 139 (1965) B1052.

### 3.4 What the lemmas do to each use

- **NG-G2 and H6's second way.**
  - Given 𝒦: in a theory with (G), every compact connected group acting on h acts trivially (Lemma G), and so does one
    acting on h and a vector frame or a scalar time function (checks J0–J4).
  - For any dynamics, given H0b and H2: a PS action on V that does not commute with Lorentz is a Lorentz-breaking
    pointwise datum (Lemma F(i)). With a Lorentz-invariant classical vacuum and a compact G₀, G₀ acts trivially on V,
    broken or not, in a linear realisation (Lemma F(ii) and its scope).
  - So H6's second way needs one of two things. One is 𝒦's gauge planes given up in a Lorentz-violating vacuum, which
    is H0b's diffeomorphism-breaking branch (§3.5). The other is a second field shifted as h is, whose charge then sits
    on the massive combination: H7b's content (§3.3). H9N did this for θ.
- **`cor:separate`** follows the same way. Given 𝒦 (Lemma G), or given H0b and H2 (Lemma F), Pati–Salam cannot act on
  the graviton's fibre, so the bundle is separate. BDGH and Weinberg–Witten are not needed for that step.
- **ITL's horn 1** closes the same way, under the Clifford compatibility the record states (§3.1). The trace also faces
  N3, since frames act within orbits (LR l.153–164).
- **FD's P1** closes too. In the separated reading "sectors do not act there" (FD l.210). The lemmas say that no theory
  with 𝒦, and no Lorentz-invariant theory with a compact gauge group, can make them act there.
- **The loop's "identified reading only" verdicts** (VBL X140; RS l.2335–2336) stay closed without H7.
  - The identified reading needs PS on V. Lemma G excludes that given 𝒦, with a vector frame or a scalar time
    function too, and Lemma F excludes it given H0b.
  - A tuned frame "buys nothing the vacuum lacks" (X138, VBL `working/B_closed_register.txt` l.336–337).
- **The Coleman–Mandula uses.**
  - Graviweak stays closed on its H7-free legs:
    - the self-dual reading needs complexification (RS l.1418–1419; LN Prop. E);
    - "so(1,3) admits no nonzero real homomorphism into so(4), since all its invariant forms are indefinite" (RS
      l.1412; so(4) REPORT l.8);
    - [I] whatever the mechanism of Nesti–Percacci's evasion of Coleman–Mandula, a compact weak group acting on V in a
      theory with 𝒦 acts trivially (Lemma G). So the evasion cannot reopen a PS-on-V route either.
  - Fact 2(b): a K-covariant gravity puts K on V, which Lemma G excludes without the soft theorems.
  - The conformal identification is H8's protection question (H8N l.476–478).
    - Its identified-reading branch closes with Lemma G.
    - Its other branch, an internal so(4,2) identified with spacetime conformal symmetry, acts on spacetime, not on V.
      It closes only on "the tower scale breaks scale invariance anyway" (H8N l.477–478), an [I] there.
    - H7a's theorem does not cover that branch, which stays as H8N left it.
- **What H7 alone still covers.**
  - **A spin–flavour symmetry acting momentum by momentum on an interacting S-matrix.**
    - The one record instance of the phrase is pointwise in disguise. In FD §8.3's massive case, "the rest-frame V₊
      (5 + 1 polarisations) makes PS a Gürsey–Radicati-type spin-flavour symmetry, which is exactly what
      Coleman–Mandula forbids" (FD l.292–293). That is the pointwise PS action on V seen on rest-frame states.
    - Lemma F covers that case given H0b. Lemma G does not, since a massive field has no gauge planes.
    - Only a genuinely momentum-dependent action stays Coleman–Mandula's, which is H7's.
  - **A single massless graviton** [A; the referee's R4].
    - At each momentum it has two helicity states, on which the little group acts by exp(±2iθ). A symmetry that
      commutes with Lorentz is then abelian on them, so every semisimple factor acts trivially.
    - A spin–flavour symmetry need not commute with Lorentz, though. su(4) has no non-trivial two-dimensional
      representation, but su(2)_L and su(2)_R do, and either could rotate the (+2, −2) pair momentum by momentum.
    - In a free theory that is a symmetry of the S-matrix. With interactions, only Coleman–Mandula and
      Haag–Łopuszański–Sohnius-type theorems exclude it, and those are H7.
  - No record route rests on either alone. Konstein–Vasiliev evades Coleman–Mandula because AdS₄ has no S-matrix,
    and it is H7b's (§3.5).

### 3.5 H7b: PS-charged spin-two content, and the corner that drops H0b

Given H0b, by Lemma F, and for gauge spin-two fields given 𝒦, by Lemma G, any Pati–Salam charge of spin-two fields
sits on a species index. For n copies of Sym²T*, the commutant of ρ_V ⊗ 1 is gl(n) ⊕ gl(n), acting on the species
index separately on the trace and traceless parts [A; the referee's R2 checks n = 2, 3]. That is extra content in the
separated reading, and it acts on no fibre. Each row below is graded as content. The first row is H7a, for comparison.

| row | grade | reason |
|---|---|---|
| H7a: PS on the observed graviton's fibre (H6's second way), and the Coleman–Mandula uses | **CLOSED (theorem), given 𝒦** (3 Nov; was "CLOSED, given H7") | Lemma G for Diff, TDiff, WTDiff and Diff × Weyl (checks G1–G4), with vector frames and scalar time functions (J0–J4); Lemma F for any dynamics, given H0b and H2; graviweak and Fact 2(b) on their H7-free legs (§3.4). The conformal identification's Coleman–Mandula branch rests on H8N's [I] and is H8's. The residue is H0b's diffeomorphism-breaking branch (below) |
| σ's Fierz–Pauli branch | **CLOSED (tested; Part V exact)**, unchanged | FPS l.20–53; FD l.313. For constant classical vevs and the positive internal metric δ_AB; condensate vacua are not covered (FPS l.25). Part V is an instance of Lemma F, as OA's G6 anticipated (G_report l.289–292) |
| massive towers (KK, strings), and a second metric's massive combinations | **MODEL-BUILDING**, unchanged | FD l.312; FPS l.231–239. The record's instances are Kaluza–Klein. On the declared Riemannian S⁵ × S³: "Spin 2: non-constant functions, Casimir masses" (`../../RESULTS_2026-09-27_kk_thresholds.md` l.71; `../../RESULTS_2026-09-27_flux_vacuum_stability.md` l.116), healthy and PS-charged on sweep B's reading [R + I]. On the bundle's own (5,3) class the tower is tachyonic (Test KS, EXIT S). They are H11†'s content (BP l.864) and open no route of their own. A second metric's massive combination, charged through h − f, is content of the same kind (§3.3) |
| higher-derivative PS-charged spin two | **CLOSED, given H0a (CLOSED (tested)), with Feynman's prescription** (was UNTESTED). Its fakeon branch is untested for PS-charged spin two, and bounded at MODEL-BUILDING [A] | [A] Around flat space the species have a spin-two kinetic operator P(□): a real polynomial of degree d in □, matrix-valued for several species, with an invertible leading coefficient. For d ≥ 2 the propagator P⁻¹ falls off at least as fast as □⁻², so the residues of P⁻¹ at its poles sum to zero. (For one species with simple real roots they alternate in sign.) They cannot all have the healthy sign. So some pole is a ghost or a tachyon, or the poles are complex (Lee–Wick pairs) or repeated (dipoles). None of these is a healthy particle, and H0a excludes them. Stelle's massive spin two is the neutral instance (FD l.259). **The fakeon branch.** A fakeon prescription removes the ghost from the asymptotic states. H0a's record tests concern the gauge-sector lock (BP l.805–811; FD l.259), so a PS-charged fakeon spin two is untested, as FD's REF2 7 said (FD l.314). [A] It can do no better than the towers: given H0b its colour is a species index (Lemma F), and its mass is declared. So the branch is filed here, in H7b, with that bound. The record reads the fakeon two ways: as one way of dropping H0a (BP l.805, l.848), and as meeting H0a's wording, since "a fakeon is not one" of the propagating modes (`../qg_bundle_scoping_2026-10/NOTE.md` l.428–429). This filing does not depend on which. Maldacena's boundary-condition removal of the ghost "has no internal-multiplet analogue" (`../constraint_sector_2026-10-27/working/B_literature.txt` l.103–111, from memory). The record's one higher-derivative sector proposed as gravity's ultraviolet is neutral (`../qg_bundle_scoping_2026-10/NOTE.md` l.434–442). On gravity's own fibre, R6 applies as well (SPEC l.411–437) |
| non-local PS-charged spin two | **MODEL-BUILDING / CLOSED as a source of numbers** (CR l.740–741; was "UNTESTED, with no candidate"), which the record counts as MODEL-BUILDING (BP l.861) | The record's candidate is Konstein–Vasiliev higher-spin gravity with matrix factors (CR l.724–741) [R; L secondary]. It is an H7-dropping framework, not H11†'s content: it "evades Coleman–Mandula and Weinberg–Witten on AdS₄" (CR l.726–727), where there is no S-matrix, and the record files it as "a candidate for H7's non-local row" (CR l.730–732, l.741). Its colour is internal, commuting with the AdS₄ isometries, as Lemma F requires. "K1 fails (no separated PS bundle); J9 (Λ > 0) fails for unbroken AdS₄; R5: nothing fixed survives the breaking." In flat space the record cites soft theorems against a massless spin two "carrying non-abelian charge" (Weinberg 1964; Porrati 2008; `../design_report.md` l.29). Its audit notes that "Escapes from that theorem need higher-spin towers or non-flat backgrounds" (`../old_ideas_audit_2026-10-25/working/kill_audit_K1_killers.txt` l.205), and Konstein–Vasiliev uses both. The flat-space no-go theorems are S-matrix statements, which do not assume a local Lagrangian (Bekaert–Boulanger–Sundell, Rev. Mod. Phys. 84 (2012) 987, abstract checked) [L]. BGKM's single-form-factor gravity, the record's one non-local spin-two object, is PS-neutral (SPEC l.413) |
| other PS-charged spin two in the record | not a record grade | The GU audit, exploratory, unrefereed and uncommitted (`../gu_audit_2026-10-26/NOTE.md` l.6–7), reads the gauge–Higgs version of Geometric Unity as giving a PS-charged spin-2 multiplet in the separated reading and the charged graviton in the identified one (l.47–49). In this note's terms the first is H7b's content and the second closes with H7a |

**The corner that drops H0b as well** [R + A + C]. H0b's tuned escape (c₃ = −c₁) is "at best OPEN-GENERIC: it buys
only the polarisation" (BP l.821). With a tuned frame field and H7 dropped, could Pati–Salam act on V relative to the
frame?
- **The record's exclusion does not settle it.** CGB row 1 gives two grounds: "zero Lorentz centraliser, so PS would
  colour the graviton (BDGH, Weinberg-Witten, Coleman-Mandula); an orienting frame has c1 ~ 1e-9..6e-6 against |c13|
  <= 1e-15" (`../dynamics_options_2026-10-13/working/C_gauge_bundle.txt` l.29–31). The first is H7, dropped here. The
  second is the untuned bound, tuned away here (BP l.816–817). So the identified reading's "EXCLUDED" (BP l.508) cannot
  be cited in this corner without circularity.
- **Lemma G and H9N, as stated,** concern a group acting on h alone, so they reach only the frame-free case.
- **The joint planes close vector frames and scalar time functions.**
  - With either, a compact connected group acting pointwise and linearly on h and the frame, as a symmetry of a
    diffeomorphism-invariant theory, acts trivially (checks J0–J4, §3.3). This needs neither FD §8.3's matter premise
    (P) nor H7.
  - It also closes the residual FD's referee left, "a majorant chosen dynamically by extra fields that do not orient
    the Majorana condensate" (`../framework_design_2026-10-26/working/referee.txt` l.135–136), for frames of these
    kinds.
- **What is left** is two things.
  - A frame or foliation that breaks diffeomorphism invariance: a non-dynamical background frame, or
    foliation-preserving gravity.
    - That is H0b's own "a foliation, or a Lorentz-violating ultraviolet" (BP l.812–813), CLOSED (data), and it gives
      up 𝒦's gauge planes.
    - There BDGH, Weinberg–Witten and Coleman–Mandula do not apply as stated either, since their premises include
      Poincaré invariance and an S-matrix (RS l.1324–1330). So nothing in it is H7's.
    - FD §8.3's matter premise (P), "the PS that acts on V acts on matter only through internal indices, commuting
      with Lorentz" (FD l.284–285), remains a data premise there.
  - A second field that diffeomorphisms shift as they shift h, such as a second metric, with a frame-dependent kinetic
    term for the massive combination that is neither Einstein–Hilbert nor Fierz–Pauli (§3.3). That is PS-charged
    massive spin two, H7b's content.

### 3.6 Grade

**H7 splits into two rows, as H3 and H8 did (BP l.852–854, l.859–861).**
- **H7a, the record's uses of H7 (PS on the metric's fibre; Coleman–Mandula against internal–spacetime
  identifications): CLOSED (theorem), given 𝒦.**
  - The door leads into Lemma G, a theorem for every gauge structure the record considers with 𝒦 (Diff, TDiff, WTDiff;
    Diff × Weyl too), with vector frames and scalar time functions. That is BP's "the door leads into another theorem"
    (BP l.839).
  - Lemma F closes the same uses for any dynamics, given H0b (CLOSED (data)) and H2 (CLOSED (theorem)).
    - This parallels the H6 row, "CLOSED (theorem)" with "charged graviton, given H7" (BP l.857). OA judged that label
      "defensible under BP:784 ("leads into another theorem")" (G_report l.193–194).
    - Resting on Lemma F alone, the grade would be CLOSED (data), given H2, as H4's rests on H5 (the referee's S1(b);
      the counts are in §0).
  - Graviweak and Fact 2(b) close on their H7-free legs (§3.4). The conformal identification is H8's protection
    question: its Coleman–Mandula branch rests on H8N's [I], and H7a's theorem does not cover it.
  - What only H7 still excludes, S-matrix spin–flavour mixing (§3.4), is no record route. What both lemmas leave is
    H0b's diffeomorphism-breaking branch, and a second metric's massive combination, which is H7b's (§3.3, §3.5).
- **H7b, PS-charged spin-two content: MODEL-BUILDING.**
  - Its sub-rows (§3.5):
    - σ's Fierz–Pauli branch, CLOSED (tested);
    - the towers and a second metric's massive combinations, MODEL-BUILDING (H11†'s content, for the towers);
    - higher-derivative, CLOSED, given H0a, with Feynman's prescription; its fakeon branch untested and bounded at
      MODEL-BUILDING [A];
    - non-local, MODEL-BUILDING / CLOSED as a source of numbers (Konstein–Vasiliev, an H7-dropping framework).
  - The row is graded by its sub-rows, as the record grades H16 and H21 (BP l.870, l.875). Two of them are
    MODEL-BUILDING, the σ and Feynman branches are closed, and the [A] bound keeps the fakeon branch at MODEL-BUILDING
    at best.
  - A stricter reading would not credit that bound, and would grade the row by its weakest sub-row, as on 29 Oct (BP
    l.858). H7b would then be UNTESTED (low prior) through the fakeon branch, and the counts would be closed 19,
    MODEL-BUILDING 8, OPEN-GENERIC 4, UNTESTED 2.
  - BP's "what drops it" cell for H7, "massive or higher-derivative spin-2 multiplets", is H7b's (§8.2).
- Neither row moves an input. What would reopen them is in §5.

## 4. Screens

The entry test is SPEC's K1–K4, J1–J9 and R1–R6 with the companion screens S1–S5 (SPEC l.59–215, l.217–374,
l.375–453), NC's N1–N8 as OA corrected them (BP §9.2), and BS's three traps (BS l.21–31). Most of them concern the
vacuum, so they apply only where a door reaches it.

| screen | H4 | H7 (a: the record's uses; b: the content) |
|---|---|---|
| K1 (separate bundle, elementary connection) | the route would replace K1's "elementary" by "natural"; no route exists | a: the identified reading drops K1's "separate"; Lemma G excludes it given 𝒦, Lemma F given H0b and H2. b: CR §3.10's candidate fails K1 (CR l.738) |
| K2 (strict) and S2 (the global form) | — | does not decide: PS-charged spin two is K2-admissible (FPS l.278); for Konstein–Vasiliev "K2 can hold" (CR l.733–734) |
| K3 (one 16 per family) | — | the supersymmetric escape fails it: strict K2 leaves only N = 8, "which has no chiral matter and contradicts K3" (`../door_h8_unitary_reps_2026-10/NOTE.md` l.467) |
| K4 and R6 | — | higher-derivative terms on gravity's own fibre move the minimal-gauge metric off G_{−1/2} unless they are of R6's three forms (SPEC l.411–437). On a species index (b), R6 does not apply |
| J1 (couplings and content) | the target. None | a: the identified reading charges the graviton, against J1 and S1 (SPEC l.222–224, l.449). b: adds content |
| J3 (D5 and a light up-type doublet) | — | a: horn 1 and P1 would reach it (Tv); both close with H7a |
| J9 (Λ > 0) | — | b: fails for the non-local candidate, which needs AdS₄ unbroken (CR l.738–739) |
| R1, Trap 1 | not engaged: the connection has compact type | "If it uses a majorant, is the majorant gauge or physical?" (SPEC l.380–381). The lemmas answer it in general. A majorant-defined action on V is not a symmetry of any spin-two dynamics with 𝒦's gauge structures, with a vector frame or a scalar time function too (Lemma G, checks J). For any dynamics, physical means a frame (H0b) and gauge means a non-compact gauge group (H2, NG-G3) (Lemma F) |
| R2, Trap 2 | — | a: engaged only by horn 1, a fermion trace; it closes with H7a before Pauli democracy arises |
| R3, Trap 3 | the metric would have two jobs, graviton and gauge field; C2 is that relation failing | BS's first Trap-3 row: "gauge bundle = the metric-fluctuation bundle V \| the graviton carries PS charge \| excluded" (BS l.173), now excluded given 𝒦 (Lemma G) |
| R4 | — | — |
| R5 (both clauses) | the count does not fall, and there is no construction to predict anything | the count does not fall. Internal-colour spin two predicts nothing generic PS lacks: "any PS or SO(10) model with such a 10-plet shares it" (FPS l.242) |
| S4 (genericity) | — | b: the internal-colour content is generic |
| S5 (what it costs) | — | b: declared fields, the extra spin-two multiplets. A tuned vector frame or time function no longer buys a PS action on V (checks J) |
| N1 (an internal carrier) | consistent: the metric supplies no carrier | consistent. NC: "no such datum gives J" (NC l.57). Lemma F adds that no Lorentz-covariant datum gives a PS action on V either |
| N3 (a coupling, not a frame) | — | a: horn 1 and P1 would need a frame, which acts within orbits (LR l.153–164) |
| N7 (a sector weight non-linear in one-loop data, or non-energetic) | — | a: P1 was the record's literal reading of N7's "see V₊" (FD l.171–176; NC l.63), wording DN withdrew (BP l.1308–1311). P1 closes with H7a |
| N8 (no supersymmetric or asymptotically free rigidity) | — | supersymmetry is one of Coleman–Mandula's escapes, but the graviton stays an R-singlet (BP l.518), and strict K2 with K3 leaves only N = 8, "which has no chiral matter and contradicts K3" (`../door_h8_unitary_reps_2026-10/NOTE.md` l.464–468; OA l.357; NC §2.4) |
| N2, N4–N6 | not engaged | not engaged |

Nothing survives.

## 5. No kill test; what would reopen each door

Nothing survives the screens, so no protocol is frozen. Each door would reopen as follows, with the first check to
make:
- **H4.**
  - A gap in Lemma W would reopen clause (b) for wild groups only. Proposition 1 would still cover tame groups. First
    check: step 2's eigenvalue argument, and the claim that Proposition 1 uses (P1) only through A_η = 0 and the
    trivial Lorentz action on 𝔤.
  - The author could reject C2 as a criterion (OA's point that it "would equally close NG-G1's local door"). Then the
    rules outside Proposition 1 would be UNTESTED: rules not differentiable at η; rules whose first variation is
    non-linear; rules whose linear first variation is discontinuous or fails (P3); and non-local rules with a
    non-tempered kernel.
    - Prior for the first three kinds: nil, since no such rule is known, and every one would have to give smooth
      connections without a usable linearisation (§2.4).
    - For non-tempered kernels, Proposition 1(c)'s algebra uses only the continuity of the multiplier, so it would
      plausibly extend [I]. That is not done here.
- **H7a.**
  - A gap in Lemma G would leave Lemma F (given H0b and H2). A gap in both would return H6's second way to "CLOSED,
    given H7". First check: (G)'s list of gauge structures against the record's outer theories (SPEC l.81–90), and the
    exact spectra of G2–G4 and J3.
  - The author could drop H0b together with 𝒦's gauge planes, with a frame or foliation that breaks diffeomorphism
    invariance. That is H0b's branch, where H7's theorems do not apply as stated and FD §8.3's matter premise (P) is a
    data premise.
  - A mixing action with a frame type not computed here (a tetrad, several vectors). First check: its joint planes,
    as in J3.
  - A route built on an S-matrix spin–flavour symmetry, such as an su(2) on graviton helicities, would face
    Coleman–Mandula directly. The record knows none outside Konstein–Vasiliev (H7b).
  - The conformal identification's Coleman–Mandula branch would reopen if H8N's [I] failed. That is H8's protection
    question, not H7a's theorem.
- **H7b.**
  - A PS-charged spin-two construction that fixes something the separated reading declares. Its colour would be a
    species index, so it would have to fix a coupling as content. Konstein–Vasiliev's rigidity does not survive the
    breaking (CR l.738–739), and a second metric's massive combination comes with a declared kinetic term.
  - If the author does not credit the [A] bound on the fakeon branch, the row is UNTESTED with a low prior (§3.6).

## 6. Limits

- Lemma W, Lemma F and Lemma G are short arguments made here [A]. They were refereed in two rounds, here, and are not
  in LN, H3N or the restatement. Lemma F and Lemma G generalise arguments the record has in narrower forms (§3.3,
  Remarks).
- The checks recompute facts exactly; they test nothing new.
  - `working/lemma_f_checks.py` recomputes a record fact: the commutant dimensions 2 and 0, and the inertia (6,4).
  - `working/gauge_plane_check.py` extends H9N's: the common stabiliser of twelve null gauge planes is the scalars. A
    stabiliser of fewer planes contains the stabiliser of all of them, and scalars preserve every plane, so twelve
    suffice for G1's conclusion.
  - `working/frame_plane_check.py` (J0–J4) reproduces the referee's R7 and rc2 with an independent code and other
    covectors, and adds the scalar time function.
  - `working/gauge_plane_variants_check.py` (G2–G4, B1) reproduces the referee's rc3 T1–T4 with other covectors.
  - The same sufficiency argument applies to every finite set of planes used: it gives an upper bound on the
    stabiliser, which is all the conclusions need.
- Lemma G's hypothesis lists Diff, TDiff, WTDiff and Diff × Weyl, the gauge structures the record considers with 𝒦.
  - Its frame extension is computed for a vector frame (and so a covector frame) and a scalar time function.
    Separate actions with any frame fields follow from G1–G4. Mixing actions with other frame fields are not
    computed.
  - A second metric is not excluded by its joint planes (B1). It closes on its kinetic form or by Lemma F, and its
    residue is H7b's.
- Lemma F's scope (§3.3): continuous actions, classical vacua with a c-number π_x, a compact G₀, the identity
  component, and linear realisations (compensators otherwise).
- C2 is definitional (H3N l.75–76; its referee's S4). For the rules outside Proposition 1, the physically informative
  criteria C1 (a static field) and C3 (the full algebra) are not established, because there is no usable
  linearisation.
- Lemmas F and G concern pointwise actions on finite-dimensional field fibres. S-matrix-level spin–flavour mixing is
  Coleman–Mandula's content and is not reached (§3.4).
- The conformal identification's Coleman–Mandula branch rests on H8N's [I], not on a theorem here (§3.4).
- The higher-derivative row uses the tree-level residue argument around flat space. Its fakeon branch for PS-charged
  spin two is untested, and bounded at MODEL-BUILDING by an [A] argument (§3.5).
- The literature items are from abstracts or secondary sources, as marked. Konstein–Vasiliev's matrix factors come
  from secondary sources only, here as in CR (CR l.1055–1056).
- Nothing here touches H10, the last untested door.

## 7. Referee and dispositions

*The referee (`working/referee.txt`) reviewed the 680-line draft of 12:50 on 3 Nov, independently and adversarially.
Its own exact checks are in `working/referee_checks/`: rc0 re-ran `lemma_f_checks.py` with identical output; rc1 holds
R1–R8; rc2 holds the joint frame planes without the block-diagonal assumption.*
- *It found Lemmas W, F and G correct and the H4 grade acceptable.*
- *It found four problems in the H7 half, two of which change the grade or the counts.*
- *It checked about 120 citations and the counts, and found the PROPOSED_EDITS anchors in place except H3N l.43–45.*
- *All 33 items are accepted. The table says how each was applied.*

| item | the referee's point | disposition |
|---|---|---|
| M1 | The corner that drops H0b was argued circularly: CGB row 1's "EXCLUDED" rests on H7 and the untuned bound; two of the "three closures" are for h alone; the joint gauge planes close diffeomorphism-covariant frames (R7, rc2); the residue is H0b's, outside H7's theorems | Accepted. §3.5's corner is rewritten. CGB row 1's grounds fail there; Lemma G and H9N are restricted to the frame-free case; the joint planes are recomputed here (J0–J3, an independent code with other covectors) and extended to a scalar time function (J4); the residue is H0b's diffeomorphism-breaking branch; FD's REF2 5 residual is closed for these frames. §3.6, §5 and §6 follow. rc2's no-compact-element step is exact, not only numerical: the basis spectra are exact and the algebra is solvable, so Lie's theorem applies (J3). Round 2 (its M2) narrowed "frames" to the vector frames and scalar time functions computed, and added a second metric's case, whose residue is H7b's |
| M2 | CLOSED (theorem) with MODEL-BUILDING content rows; Konstein–Vasiliev is an H7-dropping framework, not H11†'s content | Accepted, option (a). H7 splits into H7a (the record's uses), CLOSED (theorem), given 𝒦, and H7b (PS-charged spin-two content), MODEL-BUILDING. Counts: 33 rows, closed 19 (8/5/6), MODEL-BUILDING 9, OPEN-GENERIC 4, UNTESTED 1. Option (b) and the S1(b) variant are given as alternatives (§0), and the "what drops it" cells are rewritten (§8.2) |
| M3 | Not every use of H7 is PS on V: the record uses Coleman–Mandula against graviweak and the conformal identification, and Fact 2(b) uses the soft theorems | Accepted. §3.1 lists both kinds of use, and §3.4 gives each Coleman–Mandula use its H7-free leg. "No record route uses one" became "no record route rests on it alone" |
| M4 | The single-graviton claim fails for su(2)_L and su(2)_R | Accepted. The sentence now covers Lorentz-commuting actions only, and says that an su(2) rotating the helicity pair is H7's (§3.4) |
| S1 | Base H7's grade on Lemma G given 𝒦, or relabel it CLOSED (data) | Accepted, option (a). H7a rests on Lemma G given 𝒦. The step from 𝒦1 to the gauge planes is made explicit [A]: N_k is maximal isotropic, so with full Diff the planes of light-like waves are exactly the N_k. After round 2 (its M1) Lemma G also covers TDiff, WTDiff and Diff × Weyl. Lemma F is kept as the dynamics-independent complement. Option (b)'s label and count are given (§0, §3.6) |
| S2 | Lemma F's missing scope: continuity, classical vacua, non-linear realisations, compactness of G₀, G₀ only, broken factors | Accepted, all six (§3.3, *Scope*). FPS's conditions are carried wherever Part V is cited. The non-linear case uses the referee's argument |
| S3 | The higher-derivative row's "theorem" label; REF2 7; the sum rule | Accepted. The row is relabelled "CLOSED, given H0a (CLOSED (tested)), with Feynman's prescription", and the residue sum rule is added for several species. REF2 7 is answered: the fakeon branch is untested for PS-charged spin two, and an [A] argument bounds it at MODEL-BUILDING. Round 1's draft filed it under H0a; after round 2 (its S2) it is filed under H7b with that bound, and the record's two readings of the fakeon are flagged for the author (§8.8) |
| S4 | H4 sub-cases left uncovered | Accepted. "Differentiable at η" is H3N's (P2) and (P3). The sub-cases that fall to C2 are named, with non-local rules of non-tempered kernel (§0, §2.2, §2.5, §5), and the case no note assigned is flagged (§8.8) |
| S5 | One precedent narrowed, one missing, one wording missing | Accepted. FD l.262 / REF2 5 is stated as the general claim with an incomplete reason, which Lemma F completes. Fact 2(a) is added as Lemma G's precedent, with OA G_report l.190–192. The old-ideas audit's l.206–208 wording is added (§0, §1.2, §3.3) |
| S6 | Gaps and inconsistencies in PROPOSED_EDITS | Accepted. Added: BP §3.3's H4 line; pointers at BP l.869, FD l.197 and l.207–211, SH l.853–854 and l.976, and `context/spectral_route.md` l.259. 8.1 now says "a closure by definition"; 8.2's cells are rewritten for the split; Lemma G and H7b's sub-grades are in 8.4–8.6; 8.6 is reworded |
| S7 | FD l.292–293's massive case is the pointwise action on rest-frame states | Accepted (§3.4): Lemma F covers it given H0b, Lemma G does not, and only a momentum-dependent action stays Coleman–Mandula's |
| m1 | FPS l.32 should be l.28 | Fixed (§1.1, §3.3) |
| m2 | "the Lorentz-invariant vacua have rank ≤ 1" is BP's and FD's wording | Fixed: FPS's own wording is quoted (§3.3) |
| m3 | SPEC line numbers | Fixed (§0, §3.2, §4) |
| m4 | BS l.171 should be l.173 | Fixed (§4) |
| m5 | H3N §0's line is l.36–37 | Fixed (§8.7) |
| m6 | The ST referee quote is at l.281–284 | Fixed (§1.1) |
| m7 | "the isometries act trivially on the fibres" is H3N (P1)'s wording | Fixed (§2.3) |
| m8 | u(1) is covered by the variant, not by (W); (W) is a positive Yang–Mills term | Accepted, both (§0, §2.3). The "Outside the target" remark says that H4's grade uses H0a there |
| m9 | Lemma W serves the whole region where (a) fails | Fixed (§2.2) |
| m10 | Apply Peetre to F⁽¹⁾ | Fixed (§2.2) |
| m11 | Lemma G's proof: local parameters; "include" or "are"; "unbroken" | Accepted (§3.3). The proof uses local parameters. Hypothesis (G) now lists the gauge structures it covers (round 2's M1). Weyl's extension is outside 𝒦, since G₋½(η, η) = −4, and check G4 covers it anyway. Breaking by Lorentz scalars is allowed, and a vector vev is the frame case |
| m12 | Epstein–Thurston's pages | Fixed: 219–236 (§2.4) |
| m13 | `lemma_f_checks.py`'s stale docstring | An erratum is in §9; the script is left as run |
| m14 | SUMMARY.md missing | No change needed: it was written at 12:37, and it is revised after the referee (round 2's m8 agrees) |
| m15 | "Healthy" is sweep B's reading | Tagged [R + I], with the cited wording (§1.2, §3.5) |
| m16 | The GU audit is unrefereed | Marked "exploratory, unrefereed and uncommitted"; its "Either way it is closed" is no longer listed as a record grade (§1.2, §2.2, §3.5) |
| m17 | Matter frames are H0b's, not H3's | Fixed (§3.3). Diffeomorphism-covariant vector frames are now covered by J0–J3 |
| m18 | X140's basis | Fixed (§3.4): given 𝒦 (Lemma G) or H0b (Lemma F), with X138 cited for the tuned case |
| m19 | The screen table: N7, K3, J3, S2, the R2 and N1 rows | Fixed (§4). The R1 row now cites Lemma G, as suggested |
| m20 | BP invokes H7 in more than one place | Fixed (§1.1, §3.1) |
| m21 | Lemma F(ii)'s covariance | Accepted (§3.3): π_x unchanged or changed by an inner automorphism, with the soldering case named |
| m22 | Horn 1 reduces to V only under Clifford compatibility | Accepted (§3.1): the condition is carried, with the record's statement |

### Round 2

*The same referee checked the parts that changed after round 1 (`working/referee_round2.txt`, on the 14:32 draft),
with a new exact check, `working/referee_checks/rc3_round2_planes.py` (T1–T5).*
- *It found that Lemma G's local-parameter proof, the frame checks J0–J4 (with the Lie's-theorem step exact), the
  H7a/H7b split, every count and alternative, the corner's repair, the answers to round 1's M4 and S7, the §8 anchors
  and the §7 dispositions hold, except as listed below.*
- *None of its 13 items changes a grade or a count. All are accepted.*

| item | the referee's point | disposition |
|---|---|---|
| M1 | "(G) given 𝒦" assumed full Diff. The record admits unimodular (TDiff) and WTDiff outer theories that keep 𝒦 by declaring the sign (SPEC l.81–90), with smaller planes; rc3 T1–T3 find their stabilisers, and Diff × Weyl's, solvable with real spectra | Accepted. (G) now lists Diff, TDiff, WTDiff and Diff × Weyl, and the proof covers each. Checks G2–G4 reproduce T1–T3 with other covectors (11-dimensional, derived series 11, 9, 0, real spectra). "(G) given 𝒦" is rewritten with SPEC l.81–90; the Weyl remark stays, no longer load-bearing (§0, §3.3, §3.6, §5, §6, §8) |
| M2 | "Frames included" overstates J0–J4. A second metric leaves the joint planes open on h − f (rc3 T4). That case closes by the kinetic form, by Fierz–Pauli or by Lemma F, and its residue is H7b's | Accepted. The wording now names vector frames and scalar time functions. Check B1 reproduces T4. The second-metric case is added to Lemma G's scope, to the frames paragraph with its three closures, to the corner's "What is left", to the towers row, and to §3.6, §5, §6 and §8 |
| S1 | The conformal identification's Coleman–Mandula branch closes only on H8N's [I] | Accepted. H7a's theorem covers the PS-on-V uses, graviweak and Fact 2(b). The conformal identification is H8's protection question, with its Coleman–Mandula branch on H8N's [I], and H7a's theorem does not cover it (§0, §3.4, §3.5, §3.6, §5, §6, §8.2) |
| S2 | Filing the fakeon branch under H0a buys nothing, and by the note's own rule would make H0a MODEL-BUILDING | Accepted, the first option. The branch is filed under H7b with its [A] bound, the drafted note for BP's H0a row is dropped, and the stricter reading is stated as not crediting the bound (§0, §3.5, §3.6, §5, §6, §8) |
| S3 | The species-index claim needs its conditions | Accepted: "given H0b (Lemma F), or for gauge spin-two fields given 𝒦 (Lemma G)" (§0, §3.5, §8.2, §8.6) |
| m1 | Maximal isotropy by the Witt index | Accepted (§3.3, and the round-1 S1 row) |
| m2 | "(P)" names two premises | FD's is now "FD §8.3's matter premise (P)" throughout; SPEC's closure premise is not used by symbol (§8.8 notes the clash) |
| m3 | Konstein–Vasiliev evades Coleman–Mandula because AdS₄ has no S-matrix | Fixed (§0, §3.4, §3.5) |
| m4 | A linear but discontinuous first variation has a linear term | Fixed: grouped with the (P3) failures (§0, §2.2, §2.5, §5) |
| m5 | "given H0b and a compact G₀" | Fixed, with the second-metric case added there (§3.3) |
| m6 | σ's grade without FPS's conditions in §8.5 and §8.6 | Fixed |
| m7 | BP §3.2's "Open only as declared input" could gain H7b | Added to §8.7 |
| m8 | Round 1's m14 was the referee's error | Noted in the m14 row |

## 8. PROPOSED_EDITS (dated record notes)

**STATUS: §8.1–§8.7 APPLIED on 3 Nov at the author's request ("Yes, apply them"); §8.8 NOT applied. Nothing is
committed.**
- *How.* `working/apply_record_edits.py` found each target by its anchor text, as the file stood at that moment, and
  required it to occur exactly once. Log: `working/apply_record_edits_run1_output.txt`. All 41 edits went in, in 9
  files, and no anchor was missing or repeated. Each file kept its line endings: START_HERE.md CRLF, the rest LF.
- *What went in.*
  - BP: the H4 row and the H7 row (split into H7a and H7b) were replaced, and these are the only replacements.
    Everything else in BP is an added dated note:
    - the 3 Nov counts note after the 31 Oct update;
    - §9.3: the opening paragraph, the H4 and H7 items, the MODEL-BUILDING count, and the ITL residue;
    - §2.1's H4 door; §2.2's H6 second way and H7 door;
    - the H6 and H15 rows; §1.4 corollary (iii);
    - §3.2 items 2 and 3, "Open only as declared input", the H6 line, and a new line for H4 and H7a;
    - §3.3's new H4 line; §6's H4 clause analysis;
    - the counts in §0 item 3, §8 "Still open" and §9 "What stays".
  - START_HERE.md: "What stays open" (§8.5), the door-H3 entry, and the ITL entry.
  - OA: l.40, and §4 item 3.
  - FD: §7's P1 row and its paragraph; §8.4's higher-derivative row, non-local row, and "H7 stays UNTESTED".
  - ITL: both "Horn 1: CLOSED (theorem), given H7." lines (§0 and the verdict).
  - Pointers: H3N §0 and §6, NC §3, LR §1, and LN §4.
- *Not applied:*
  - §8.7's two optional items: the creative round's own proposed FD line (CR l.1080–1082), and the 8.5 note in the
    context packs. The `context/spectral_route.md` l.259 pointer was left out at first and added later on 3 Nov, in
    the wording of START_HERE's ITL entry;
  - all of §8.8, which is not drafted;
  - no paper was edited.
- *Differences from the drafted text below:*
  - In table cells (BP's H6 and H15 rows, LR's row) the dated notes are plain text, as those tables' own dated notes
    are, not italic. The H15 note went in as a parenthetical right after "closed given H7".
  - §9.3's first note went at the end of the opening paragraph, not after "The untested doors are unrated.", so as not
    to split the paragraph's next sentence.
  - BP §2.1 (H4's door) and §2.2 (H7's door) got the §8.4 notes with the source path added.
    - In §2.1, "H4 leaves this list." was dropped, since there is no list there.
    - In §2.2, "H7 leaves this list, and H7b joins the MODEL-BUILDING doors below." became "The door counts change
      (§3.1, the 3 Nov update)."
  - BP §2.2's H6 note cites the door H9 note by path, `../door_h9_redundancy_2026-10-15/NOTE.md` l.174–177, so that
    the line numbers do not read as BP's. It also gives this note's path, and writes "EXCLUDED" in double quotes.
  - BP §1.4 corollary (iii) follows an existing 31 Oct note, so it reads "*3 Nov: dropping H6 that way also runs into
    𝒦, by Lemma G, and into H0b and H2, by Lemma F (path).*" instead of "*3 Nov: and, by Lemma G, into 𝒦; ...*".
  - BP §3.2 items 2 and 3 got one note each, each with its door's new grade, instead of one shared note.
  - For some places §8.7 gave the place and the content but not the words. The wording there was written from §8.3's
    counts and §0's grades, in each place's own format:
    - BP §3.2's new H4/H7a line;
    - the counts in BP §0 item 3, §8 and §9;
    - FD §8.4's three notes;
    - the pointers in H3N, NC, LR and LN.
  - The FD §7 note went in both places §8.7 names: P1's last cell and the paragraph.
  - Source paths were added to the ITL notes, to START_HERE's two pointers (from the repo root), and to BP §6's note.

*The drafted text follows, as it stood before the apply. Line numbers are those of 3 Nov before the edits, in files
that other sessions are editing, so each target is also given by its anchor text. Paths inside the drafted notes are
written as they would read from the target's own folder.*

### 8.1 BP door table, row H4 (BP l.855)

Replace the row
`| H4 regularity | non-smooth rules; wild groups | not examined | UNTESTED |`
with
`| H4 regularity | non-smooth rules; wild groups | not examined. 3 Nov (doors H4/H7 scoping, refereed twice): a rule differentiable at η in the door H3 note's sense (its (P2), (P3)) has F⁽¹⁾ = 0 whatever its order or class (its Prop. 1(c)); Lemma W makes clause (b) redundant for every structure group with a positive Yang–Mills term invariant under the whole group, so Prop. 1 covers wild groups; a rule outside Prop. 1 (not differentiable at η, or non-local with a non-tempered kernel) has, like every functional of the metric, no quanta of its own (door H3 note, C2), a closure by definition. The door reduces to H5 | CLOSED (data), given 𝒦 (3 Nov; was UNTESTED) |`

### 8.2 BP door table, row H7 (BP l.858): split into two rows

Replace the row
`| H7 spin-two premises | massive or higher-derivative spin-2 multiplets | not examined. 29 Oct (Test FPS, refereed): σ's Fierz–Pauli branch CLOSED (tested; Part V exact); massive charged towers MODEL-BUILDING (FD §8.4); higher-derivative and non-local still not examined | UNTESTED |`
with the two rows
`| H7a spin-two premises, as the record uses them | PS on the metric's fibre V (or its spinor module) without BDGH, Weinberg–Witten or Coleman–Mandula; an internal algebra identified with Lorentz symmetry | 3 Nov (doors H4/H7 scoping, refereed twice): the four uses that put PS on V (NG-G2's "any other way", cor:separate, the indefinite-trace lemma's horn 1, FD §7's P1) close without H7. Lemma G: in a theory whose gauge symmetries shifting h are those of Diff, TDiff or WTDiff (or Diff × Weyl), a compact connected group acting pointwise on h must preserve every pure-gauge plane, which only a solvable algebra with real spectra does (for Diff, the scalars), so it acts trivially; a vector frame or a scalar time function does not change this (joint gauge planes). Lemma F: given H0b and H2, the same for any dynamics. Graviweak closes on its H7-free legs (complexification; no real so(1,3) → so(4)), and the design report's Fact 2(b) by Lemma G; the conformal identification is H8's, and its Coleman–Mandula branch rests on the door H8 note's [I] (the tower scale). Left: frames or foliations that break diffeomorphism invariance, H0b's branch, where H7's theorems do not apply as stated; a second metric's massive combination is H7b's | CLOSED (theorem), given 𝒦 (3 Nov; was UNTESTED, inside the H7 row) |`
`| H7b PS-charged spin-two content | massive, higher-derivative or non-local spin-2 multiplets | 29 Oct (Test FPS, refereed): σ's Fierz–Pauli branch CLOSED (tested; Part V exact, for constant classical vevs); massive charged towers MODEL-BUILDING (FD §8.4). 3 Nov (doors H4/H7 scoping, refereed twice): given H0b (Lemma F), or for gauge spin-two fields given 𝒦 (Lemma G), the colour of a spin-two field is a species index, as for a second metric's massive combination; higher-derivative, a ghost with Feynman's prescription (H0a), its fakeon branch untested and bounded at MODEL-BUILDING; non-local, the creative round's Konstein–Vasiliev candidate, MODEL-BUILDING / CLOSED as a source of numbers (its §3.10) | MODEL-BUILDING (3 Nov; was UNTESTED, inside the H7 row) |`

### 8.3 BP counts (after the 31 Oct update, BP l.904)

Add:
"*Updated 3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice): H7's row is split into H7a, the record's
uses of H7, and H7b, PS-charged spin-two content, so the table has 33 rows. H4 moves from UNTESTED to CLOSED (data),
given 𝒦; H7a is CLOSED (theorem), given 𝒦; H7b is MODEL-BUILDING. The counts become: closed 19 (theorem 8, adding H7a;
data 5, adding H4; tested 6); MODEL-BUILDING 9, adding H7b; OPEN-GENERIC 4; UNTESTED 1 (H10, low prior). If §3.2 item
5's criterion is dropped: closed 18 (theorem 7) and OPEN-GENERIC 5.*"

The note's §0 and §3.6 give the author three alternatives: one H7 row graded MODEL-BUILDING; H7a resting on Lemma F
alone; and the stricter reading of H7b, which does not credit the bound on its fakeon branch.

### 8.4 BP §9.3 (BP l.1321–1335, l.1351)

- After "No item below has a result in the record that lowers the input count. The untested doors are unrated."
  (l.1321): "*3 Nov: H4 and H7 are now graded (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice), so the
  one untested door left is H10, rated low prior (§3.2 item 4). Neither grade lowers the input count.*"
- After "H4, non-regular rules; clause (b) is unexamined." (l.1324): "*3 Nov: CLOSED (data), given 𝒦. Rules
  differentiable at η have F⁽¹⁾ = 0 (door H3 note, Prop. 1(c)); clause (b) is redundant for every structure group with
  a positive Yang–Mills term invariant under the whole group (Lemma W); the rules outside Prop. 1 have no quanta of
  their own (C2), a closure by definition. H4 leaves this list.*"
- After the H7 item's 29 Oct note (l.1326–1328): "*3 Nov: H7 splits. H7a, the record's uses, is CLOSED (theorem),
  given 𝒦. In a theory whose gauge symmetries are those the record considers with 𝒦 (Diff, TDiff, WTDiff), a compact
  group acting on h acts trivially, with a vector frame or a scalar time function too (Lemma G); given H0b and H2 the
  same holds for any dynamics (Lemma F). Graviweak and Fact 2(b) close on H7-free legs; the conformal identification's
  Coleman–Mandula branch is H8's, on an [I]. H7b, PS-charged spin-two content, is MODEL-BUILDING. Its
  higher-derivative row is a ghost with Feynman's prescription (H0a), and its fakeon branch is untested for PS-charged
  spin two and bounded at MODEL-BUILDING. Its non-local row has the creative round's Konstein–Vasiliev candidate,
  MODEL-BUILDING / CLOSED as a source of numbers (`../creative_round_so10_2026-10-29/NOTE.md` §3.10). H7 leaves this
  list, and H7b joins the MODEL-BUILDING doors below.*"
- After "*31 Oct: eight, since H14′ is now CLOSED (theorem).*" (l.1335): "*3 Nov: nine again, with H7b (doors H4/H7
  note).*"
- After the ITL residue "H7, for horn 1." (l.1351): "*3 Nov: horn 1 closes without H7, given 𝒦 (Lemma G) or given
  H0b and H2 (Lemma F), under the Clifford compatibility the record states (doors H4/H7 note §3.1).*"

### 8.5 START_HERE, "What stays open" (SH l.1009–1012)

After the last 3 Nov note on l.1012, add:
"*3 Nov: doors H4 and H7 are graded (`spectral_route_2026-09/notes/doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed
twice; neither lowers the input count). H4 is CLOSED (data), given 𝒦. H7 splits in two. Its uses in the record (PS on
the metric's fibre; Coleman–Mandula against internal–spacetime identifications) are CLOSED (theorem), given 𝒦: in a
theory with the gauge structures the record considers with 𝒦, a compact group acting on the graviton's fibre acts
trivially, with a vector frame or a scalar time function too (Lemma G), and with H0b and H2 the same holds for any
dynamics (Lemma F). The PS-charged spin-two content it would admit is MODEL-BUILDING: σ's Fierz–Pauli branch CLOSED
(tested, for constant classical vevs), towers MODEL-BUILDING, higher-derivative a ghost given H0a (its fakeon branch
untested, bounded at MODEL-BUILDING), non-local the creative round's Konstein–Vasiliev candidate, MODEL-BUILDING /
CLOSED as a source of numbers. The one untested door left is H10, rated low prior.*"

### 8.6 OA (relevant: it corrected H7's stated reason)

- After §4 item 3 (OA l.352–359): "*3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice): H7 is now
  split and graded. Its record uses are CLOSED (theorem), given 𝒦 (Lemma G; Lemma F given H0b and H2). The two lemmas
  say where a PS charge of spin-two fields can sit: given H0b, or for gauge spin-two fields given 𝒦, on a species
  index, not on V. The multiplets' own grades come from Test FPS, FD §8.4, the creative round §3.10 and that note:
  σ's Fierz–Pauli branch CLOSED (tested, for constant classical vevs), towers MODEL-BUILDING, higher-derivative a ghost
  given H0a, non-local MODEL-BUILDING / CLOSED as a source of numbers; as a row, MODEL-BUILDING.*"
- After "the zero centraliser (NG-G2, given H7);" (OA l.40): "*3 Nov: NG-G2's physical step also holds without H7,
  given 𝒦 (Lemma G) or given H0b and H2 (Lemma F) (`../doors_h4_h7_scoping_2026-11-03/NOTE.md` §3.3).*"

### 8.7 Further places (optional; the same wording, or a pointer)

- BP §2.1, H4's door (l.491, "**Status: UNTESTED.**"): the 8.4 H4 note.
- BP §2.2, H6's second way (l.512, "**Status: CLOSED, given H7.**"): "*3 Nov: also given 𝒦 alone, by Lemma G, which
  extends the door H9 note's gauge-plane argument (l.174–177, which this row never cited) and design-report Fact 2(a)
  to the whole group, to TDiff and WTDiff, and to vector frames and scalar time functions; and given H0b and H2 for any
  dynamics, by Lemma F (doors H4/H7 note). CGB row 1's 'EXCLUDED' rests on H7 and the untuned frame bound; Lemma G
  does not.*" H7's door (after l.532): the 8.4 H7 note.
- BP door table:
  - row H6 (l.857, "charged graviton, given H7"): "*3 Nov: also given 𝒦 (Lemma G) or given H0b and H2 (Lemma F).*"
  - row H15 (l.869, "on the fibre's own spinor module the trace is the charged graviton, closed given H7"): "*3 Nov:
    closed without H7 too (doors H4/H7 note, Lemmas F and G).*"
- BP §1.4, corollary (iii) (l.369, "dropping H6 one way runs into H7"): "*3 Nov: and, by Lemma G, into 𝒦; by Lemma F,
  into H0b and H2.*"
- BP §3.2, items 2 and 3 (l.914–920): "*3 Nov: answered (doors H4/H7 note); H4 and H7 leave this list.*"
- BP §3.2, "Open only as declared input" (l.936–941): add "- PS-charged spin-two content (H7b), as declared fields with
  declared masses (*3 Nov*, doors H4/H7 note)."
- BP §3.2, "Closed only by an argument, an unrefereed lemma, or a premise" (l.943–952):
  - at the H6 line (l.946): "*3 Nov: H6's second way now closes given 𝒦 (Lemma G) and given H0b and H2 (Lemma F),
    without H7's dynamical premises.*";
  - a new 3 Nov line: H4, through the door H3 note's Proposition 1(c), Lemma W and C2; and H7a, through Lemmas G and
    F. Both lemmas are refereed only in the doors H4/H7 note.
- BP §3.3, "Closed by observation or consistency" (l.954–961): add "- H4 (*3 Nov*): it reduces to H5 (doors H4/H7
  note), so it closes with it, as H3's non-local rules do."
- BP counts elsewhere: §0 item 3 (after l.97), §8's "Still open" (l.1176), §9's "What stays" (l.1226).
- BP §6 (l.1080, "H4's clause analysis" among the unchecked [I] steps): "*3 Nov: checked and refereed in the doors
  H4/H7 note.*"
- FD §7, P1 (FD l.197), and the paragraph "A non-commuting one is excluded physically only with BDGH, Weinberg–Witten
  and Coleman–Mandula (`cor:separate`), i.e. given H7" (FD l.207–211): "*3 Nov: also excluded given 𝒦 (Lemma G) or
  given H0b and H2 (Lemma F), without H7 (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).*"
- FD §8.4 (FD l.314–315, l.321–323): the higher-derivative row (CLOSED, given H0a, with Feynman's prescription; its
  fakeon branch untested and bounded at MODEL-BUILDING, in H7b), the non-local row (CR §3.10's candidate and grade),
  and "H7 stays UNTESTED" (now split: H7a CLOSED (theorem), given 𝒦; H7b MODEL-BUILDING). CR's own proposed FD line
  (CR l.1080–1082), not applied so far, could go in with them.
- ITL l.68 and l.340 ("Horn 1: CLOSED (theorem), given H7"): "*3 Nov: or given 𝒦 (Lemma G), or given H0b and H2
  (Lemma F), under the Clifford compatibility the record states.*"
- START_HERE:
  - l.853–854 (the door H3 entry, "non-regular rules (H4, untested)"): "*3 Nov: H4 is now CLOSED (data), given 𝒦
    (doors H4/H7 note).*";
  - l.976 (the ITL entry, "closed given H7"): "*3 Nov: also without H7 (doors H4/H7 note, Lemmas F and G).*"
- `context/spectral_route.md` l.259 (the ITL line, "closed given H7"): the same pointer. The 31 Oct record turn updated
  "this file and the two packs" (SH l.1102), so the packs may want the 8.5 note too.
- H3N §0 (l.36–37) and §6 (l.282–284), NC §3 (l.192), LR §1 (l.55), and LN §4's scope list (l.223, "non-regular rules
  for C and D"): pointers to this note.

### 8.8 Noticed, outside this note's scope (not drafted)

- Test FPS has no entry in START_HERE, PAPERS.md or the context packs (sweep A §4.5).
- `context/current_state.md` l.48 summarises the door-H3 result without "differentiable at flat space" (sweep A
  §4.9(a)). After H4's grade, "no rule built from the metric gives a PS factor" holds for every rule, but the "two
  Lie-algebra directions" clause still needs differentiability.
- START_HERE's two summaries of LN disagree on FRW (sweep A §4.9(b)). LN Theorem C is "PROVEN under (R)" (LN l.89), so
  SH l.2244 ("if regular, is flat on FRW") is right, and SH l.395–397 ("flat on FRW and, if regular, without linear
  field strength") should put FRW under "if regular" too.
- canon/'s unflagged carriers of the suspended Gate 538 (sweep A §4.6).
- RS `cor:separate`'s proof, and BS's first Trap-3 row, could rest on Lemma G (given 𝒦) or Lemma F (given H0b and H2)
  instead of on BDGH and Weinberg–Witten. That is a paper edit, for the author.
- OA's working argument G2 ("H7's real door is CM evasion", G_report l.50–53) was judged SOUND there (l.198) but never
  reached OA's NOTE or BP. This note supersedes it, but the author may want it cited where H7 is discussed.
- OA's G report lists the places downstream that write "EXCLUDED" without "given H7" (OA `working/G_work/G_report.txt`
  l.193–196). After this note their verdict holds given 𝒦 (Lemma G), or given H0b and H2 (Lemma F). So the precision
  issue OA flagged changes its condition, not its verdict.
- **The record reads the fakeon two ways.** BP's H0a row lists fakeons as one way of dropping H0a (BP l.805, l.848).
  The QG-bundle scoping reads a neutral fakeon spin two as meeting H0a's wording (`../qg_bundle_scoping_2026-10/
  NOTE.md` l.428–429). This note's filing of the PS-charged fakeon branch (H7b, with its bound) does not depend on
  which, but the author may want to settle the reading.
- **A case no note assigns.**
  - H3N's Proposition 1 assumes a tempered kernel. H3N assigned non-differentiable rules and wild groups to H4 (H3N
    l.282–284), but not non-local rules that are differentiable at η with a non-tempered F⁽¹⁾ kernel.
  - This note puts them with H4's non-differentiable rules, closed by C2.
  - They are not exotic [I]: an entire form factor such as e^{−□/M²} has a multiplier that grows exponentially at
    spacelike momenta.
- **Two premises named (P).** FD §8.3's matter premise and SPEC's closure premise (SPEC l.77–78) share the symbol. This
  note writes "FD §8.3's matter premise (P)" for the first and does not use the second by symbol.

## 9. Files

| file | content |
|---|---|
| `NOTE.md` | this note |
| `SUMMARY.md` | the short summary for the author |
| `working/lemma_f_checks.py` | exact checks F1–F4 (sympy). *Erratum (the referee's m13): its docstring's "Run: python -I lemma_f_checks.py" is the invocation that failed in run 1. Run 2 used plain `python` (the script reads no files). The script is left as run.* |
| `working/lemma_f_checks_run1_output_import_error.txt` | run 1, stopped: sympy is not importable under `python -I` here |
| `working/lemma_f_checks_run2_output.txt` | run 2, ALL PASS |
| `working/gauge_plane_check.py`, `working/gauge_plane_check_run1_output.txt` | check G1 (sympy), run 1, ALL PASS |
| `working/frame_plane_check.py` | checks J0–J4 (sympy), written after the referee's round-1 M1 |
| `working/frame_plane_check_run1_output.txt` | run 1, J0–J3, ALL PASS |
| `working/frame_plane_check_run2_output.txt` | run 2, adding J4 (the script's only change, with its docstring), ALL PASS |
| `working/gauge_plane_variants_check.py`, `working/gauge_plane_variants_check_run1_output.txt` | checks G2–G4 and B1 (sympy), written after round 2, run 1, ALL PASS |
| `working/sweep_A_loop_rs.txt`, `working/sweep_B_notes.txt` | the two record sweeps |
| `working/referee.txt` | the referee's round-1 report |
| `working/referee_round2.txt` | the referee's round-2 report |
| `working/NOTE_draft_1250_as_refereed.md` | the draft that round 1 reviewed, kept so that its line numbers resolve |
| `working/referee_checks/` | the referee's checks rc0–rc3 and their logs (earlier runs kept and named) |
| `working/apply_record_edits.py`, `working/apply_record_edits_run1_output.txt` | the script that applied §8.1–§8.7 on 3 Nov at the author's request (exact anchors, each required once), and its log: 41 edits in 9 files, none skipped |
