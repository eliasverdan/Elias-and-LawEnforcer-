# Doors H4 and H7 of the dynamics blueprint: scoped and graded (3 November 2026)

*Requested on 3 Nov by the session that started this one: "Scope and grade the two unrated doors H4 and H7 of the
dynamics blueprint, so that every door on the record's open list has a grade. This is a scoping note, not a
computation campaign."*

- *Status: scoping, not pre-registered. Two small exact checks, both ALL PASS:*
  - *`working/lemma_f_checks.py`, run 2. Run 1 stopped at an import error and is kept as
    `working/lemma_f_checks_run1_output_import_error.txt`.*
  - *`working/gauge_plane_check.py`, run 1.*
- *Refereed once (`working/referee.txt`); §7 gives the dispositions.*
- *The record edits in §8 (PROPOSED_EDITS) are drafted and not applied. Nothing here edits a paper, canon/,
  START_HERE.md or PAPERS.md, and nothing is committed.*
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
  - *SH = `START_HERE.md` (repo root).*
- *Tags: [R] record (file and line); [A] short argument made here; [C] computed here; [L] literature, with how it was
  checked; [I] inference.*
- *Everything here is about the constructions and routes tested, not about nature.*

## 0. Result

**Both doors close. Neither moves a declared input, nothing survives the screens, and no kill test is named.**

- **H4 (regularity): CLOSED (data), given 𝒦.** Like H3's non-local rules (BP l.854), the door reduces to H5.
  - Rules that are differentiable at the flat metric have zero linear field strength, whatever their jet order or
    class. This is H3N's Proposition 1(c), refereed: "This needs neither (R) nor class B, so local non-regular rules
    that are differentiable at η are covered too, which is H4's clause (a)" (H3N l.176–178) [R].
  - Clause (b) is not needed for the Pati–Salam factors (**Lemma W**, §2.3 [A]). For any structure group whose adjoint
    action preserves a positive-definite inner product, LN Theorem A's flatness holds with any number of components
    and any lift of the isometries. That covers every group with Lie algebra su(4), su(2) or their sum, and a single
    u(1). So Proposition 1 covers such "wild" groups too.
  - What is left is rules that are not differentiable at the flat metric. They have no linear field strength, which
    H5 asks for (BP l.184–185). And like every functional of the metric they have no quanta of their own: H3N's
    condition C2 "fails by definition, for every functional of the metric, local or not" (H3N l.75, l.233–236) [R].
    This last step is definitional. The obstruction audit already noted that C2 "would equally close NG-G1's local
    door" (OA `working/G_work/G_report.txt` l.251–252), and without a linearisation it is the only criterion left.
  - No non-regular construction exists in the record. For natural bundles, finite order and regularity are automatic
    (Palais–Terng 1977; Epstein–Thurston 1979; KMS 20.7 and 22.1), as the specialness audit cites them
    (`../specialness_audit_2026-10-25/NOTE.md` l.644–645; its `working/naturality_literature.txt` l.16–19) [R; L
    through KMS]. That literature concerns bundle functors on the diffeomorphism category, not metric-natural rules.
- **H7 (spin-two premises): CLOSED (theorem), given H0b and H2.** The door leads into H0b, which is CLOSED (data), and
  H2, which is CLOSED (theorem), whatever the spin-two dynamics.
  - Each place the record uses H7 is a Pati–Salam action on the metric's own fibre V. That covers NG-G2's "any other
    way" (BP l.254–256), `cor:separate` (RS l.1307–1333), ITL's horn 1 (ITL l.298–301) and FD §7's pointer P1
    (FD l.197).
  - **Lemma F** (§3.3 [A]; checks F1–F4): no non-trivial action of a connected compact group on V is normalised by the
    Lorentz image ρ_V(SO₀(1,3)). So in a Lorentz-invariant vacuum (H0b), with a compact gauge group (H2), Pati–Salam
    acts trivially on V, broken or not.
  - The record has this in narrower forms, none of them propagated to the door table:
    - for actions defined through a majorant: "a non-Lorentz-commuting PS action on V needs a pointwise majorant, i.e.
      a frame field. That is H0b" (FD l.262, after its referee's item 5);
    - for the soldering field: its vev "is Lorentz-invariant only if L -> sigma_0 rho(L)^{-1} sigma_0^{-1} is a
      homomorphism so(1,3) -> so(10), which is zero (LN Lemma 1); so Lorentz is broken (H0b, data)" (OA
      `working/G_work/G_report.txt` l.289–292), which Test FPS's Part V sharpened;
    - as a reframing: "a PS-charged spin-2 multiplet with PS on an internal index does not put PS on the metric's
      fibre V ...; PS acting on the Lorentz components of ANY spin-2 field, massive or not, is excluded by
      Coleman-Mandula ... So H7's real door is CM evasion (SUSY - K2; Lorentz breaking - H0b; no S-matrix)" (OA
      `working/G_work/G_report.txt` l.50–53, verdict "SOUND ... Nothing reopens", l.198). OA's NOTE carried only
      the corrected reason into the record (OA l.352–359).
  - Lemma F needs neither an S-matrix nor Coleman–Mandula's other premises, only the vacuum's Lorentz invariance and
    a compact gauge group. Against a pointwise action on V the audit's three escapes then fare as follows.
    - "No S-matrix" no longer helps: Lemma F does not use one.
    - Supersymmetry does not change the bosonic fibre, and it leaves the graviton an R-singlet. Strict K2 with K3
      leaves only N = 8, which has no chiral matter (BP l.518; `../door_h8_unitary_reps_2026-10/NOTE.md` l.464–468).
    - Lorentz breaking is H0b, CLOSED (data).
  - For the graviton's own fibre there is also a route that needs no H0b. Pati–Salam would have to preserve every
    pure-gauge plane N_k, and the stabiliser of one is not K (`../door_h9_redundancy_2026-10-15/NOTE.md` l.174–177,
    refereed: "It is not one of the charged-graviton theorems (BDGH, Weinberg–Witten)"). Check G1 extends this from
    the element θ to the whole group: the common stabiliser of the null gauge planes is the scalars (**Lemma G**,
    §3.3).
  - Pati–Salam-charged spin two is then internal-colour content: extra fields whose PS index is a species index,
    commuting with Lorentz. It touches no fibre and opens none of H7's routes. As content its rows stand as follows:
    - massive: σ's Fierz–Pauli branch CLOSED (tested; Part V exact), and the towers MODEL-BUILDING (FPS l.20–53;
      FD l.312–313) [R];
    - higher-derivative: a polynomial kinetic operator of degree two or more in □ has a ghost, a dipole or complex
      poles, so the row leads into H0a [A];
    - non-local: the record's one candidate is Konstein–Vasiliev higher-spin gravity with matrix factors, graded
      "MODEL-BUILDING / CLOSED as a source of numbers" (CR l.724–741) [R]. Its colour is internal, it needs AdS₄, and
      it is rigid only unbroken.
  - What Lemma F does not reach is a spin–flavour symmetry acting on the S-matrix, which is Coleman–Mandula's own
    content (FD l.292–293). No record route uses one.
- **Which input could have moved.** Input (vii) is "the reading of the construction (a separate gauge bundle, with
  elementary gauge fields and declared kinetic terms; Remark~\ref{rem:elementary})" (RS l.2543–2544).
  - H4 would have derived the connection, and with it the whole of (vii), from the metric.
  - H7 would at most have removed the "separate gauge bundle" part. The kinetic terms stay declared unless NG-G1 opens
    (SPEC l.229–230), and H4's grade says it does not. Through ITL's horn 1 and FD's P1 it would have reached the
    Majorana vacuum, input (i).
  - Neither moves.
- **Counts, if accepted** (§8): closed 19 (theorem 8, data 5, tested 6), MODEL-BUILDING 8, OPEN-GENERIC 4,
  UNTESTED 1 (H10, low prior). If BP §3.2 item 5's naturalness criterion is dropped: closed 18 (theorem 7) and
  OPEN-GENERIC 5.
- **New here** [A]:
  - Lemma W;
  - Lemma F, as the general form of the record's three narrower arguments above;
  - Lemma G, H9N's gauge-plane argument for the whole group (check G1);
  - the carry-over of H3N's Proposition 1(c) and C2 to H4. OA had noted the C2 point (G_report l.251–252).

  A by-product: NG-G2's physical step, `cor:separate`'s separation and ITL's horn 1 hold given H0b and H2 (Lemma F),
  and on the graviton's own fibre given diffeomorphism invariance alone (Lemma G), without BDGH or Weinberg–Witten.
  Using that in the restatement would be a paper edit, left to the author.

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
| H7's one use in BP | NG-G2: "Acting non-trivially on V in any other way, it acts non-trivially on the graviton polarisations, and H7 excludes that charged graviton"; H6's second way "CLOSED, given H7" | BP l.254–256, l.507–512 |
| `cor:separate` | "If the Pati--Salam algebra acted on the fibre, it would act nontrivially on the graviton polarisations ... We therefore take the Pati--Salam bundle to be separate from the fibre." The proof cites BDGH, Weinberg–Witten and Coleman–Mandula: "These physical results, applied to the algebraic fact, are the reason for the separation." | RS l.1307–1333 |
| H7 in ITL | "Horn 1: the fibre's own spinor module. PS acts on C³² and must rotate the index a, that is, act on V. This is H6's second way ... CLOSED, given H7." Grade "Horn 1: CLOSED (theorem), given H7." | ITL l.298–301, l.68, l.340 |
| H7 in FD §7 | P1, "the sector acts on the graviton's own polarisation space ... a Pati–Salam action on V": "CLOSED, given H7" | FD l.197 |
| H7's sub-doors | PS on the observed graviton's fibre "CLOSED, given H7"; "The observer route H0b is the record's data closure for the frame-field part"; massive towers MODEL-BUILDING; σ CLOSED (tested; Part V exact) since 29 Oct; higher-derivative "UNTESTED (REF2 7) \| expected ghosts (Stelle-type)"; non-local "UNTESTED, with no candidate" | FD l.311–315 |
| the observer route | "a non-Lorentz-commuting PS action on V needs a pointwise majorant, i.e. a frame field. That is H0b, with `rem:observers`'s c₁ ≈ 2 × 10⁻⁹–6 × 10⁻⁶ against \|c₁ + c₃\| ≲ 10⁻¹⁵ (REF2 5)" | FD l.262 |
| CM and spin–flavour | "In the massive case the rest-frame V₊ (5 + 1 polarisations) makes PS a Gürsey–Radicati-type spin-flavour symmetry, which is exactly what Coleman–Mandula forbids." | FD l.292–293 |
| Test FPS | "Every Lorentz-invariant vacuum has rank ≤ 1, so it cannot solder"; V1 "is the elementary fact that the only Lorentz-invariant symmetric tensor is η_μν"; "H7 stays UNTESTED through its higher-derivative and non-local rows" | FPS l.32, l.82, l.51–52 |
| OA | "the zero centraliser (NG-G2, given H7)" SOUND; "H7's stated reason ... does not bear on massive or higher-derivative PS-charged spin-2 multiplets" | OA l.40, l.352–359 |
| NC | "Untested doors: H4; H7 (model-building, FD §8); ..." | NC l.192 |
| the ST referee | "the single-field fourth-order spin-2 Gaussian has no local contour for theta >= pi/2 ...; an auxiliary massive spin-2 (ghost) formulation is not covered." It concerns the PS-neutral Weyl² mode and the contour question, not a PS-charged field. | ST `working/referee_report.txt` l.282–285; ST `NOTE.md` l.373–375 |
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
  - The gauge–Higgs reading of Geometric Unity gives a PS-charged spin-2 multiplet, "Either way it is closed"
    (`../gu_audit_2026-10-26/NOTE.md` l.47–49; uncommitted).
  - The higher-derivative sector that R6 allows "drops one of H7's premises, BDGH's 'at most two derivatives', but
    only for the neutral graviton", so "H7 therefore stays UNTESTED" (`../qg_bundle_scoping_2026-10/NOTE.md`
    l.434–442).
  - On Maldacena's boundary-condition removal of conformal gravity's ghost: "It is specific to the spacetime Weyl^2
    action and has no internal-multiplet analogue" (`../constraint_sector_2026-10-27/working/B_literature.txt`
    l.103–111) [L-memory there].
  - The record has PS-charged massive spin-two Kaluza–Klein towers in two cases.
    - Healthy, with Casimir masses on the Riemannian S⁵ × S³, inside a line closed for other reasons
      (`../../RESULTS_2026-09-27_kk_thresholds.md` l.71; `../../RESULTS_2026-09-27_flux_vacuum_stability.md` l.116).
    - Tachyonic on the bundle's own (5,3) class: Test KS, EXIT S.
  - The charged-graviton fact's own literature: "a massless spin-2 particle carrying non-abelian charge, which
    flat-space soft theorems forbid (Weinberg 1964; Porrati, Phys. Rev. D 78, 065016 (2008) ...)"
    (`../design_report.md` l.29). Its audit: "Escapes from that theorem need higher-spin towers or non-flat
    backgrounds, which are not on the table" (`../old_ideas_audit_2026-10-25/working/kill_audit_K1_killers.txt`
    l.200–206).
  - The audit also found that "Choosing K (a maximal compact of SO(6,4)) needs an observer polarisation" (same file,
    l.206).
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

- **Differentiable at the flat metric, of infinite order or outside class B** [R].
  - H3 keeps open-embedding functoriality, so the rule is local (BP l.177–178). Its linearisation at η then does not
    enlarge supports, so it is a differential operator with constant coefficients (Peetre, the step LN uses at
    l.185), and its Fourier multiplier is polynomial: continuous and tempered.
  - H3N's Proposition 1(c) then gives F⁽¹⁾ = 0: "For continuous multipliers (polynomial ones are the local rules),
    a·k² = 0 forces a = 0, so F⁽¹⁾ = 0. This needs neither (R) nor class B, so local non-regular rules that are
    differentiable at η are covered too, which is H4's clause (a)" (H3N l.176–178).
- **Not differentiable at the flat metric** [R + A].
  - Theorem A needs only (b) (LN l.230–231), so the connection is still trivial on Minkowski space.
  - F has no linear term around Minkowski, and H5 asks for one (BP l.184–185; LN l.111–112). That is BP's own [I]
    step (BP l.489–490).
  - The physical reason does not need differentiability. A metric-natural connection is a functional of the metric,
    with no Cauchy data of its own, so it has no quanta: no gluon jets, no W or Z resonances. That is H3N's condition
    C2, "a necessary property of an observed Standard Model gauge boson", which "fails by definition, for every
    functional of the metric, local or not" (H3N l.75, l.232–236).
  - So this sub-case closes by definition. The audit saw that C2 "would equally close NG-G1's local door", and that
    for H3 "the decision rests in practice on C1 and C3" (OA `working/G_work/G_report.txt` l.251–252). Here C1 (a
    static field) and C3 (the full algebra) cannot be evaluated, since there is no linearisation. What carries the
    sub-case is H5's own wording, a nonzero linear field strength, together with C2.
  - The gauge-theory audit makes the same point by counting: "anything fixed by g has at most 2 polarisations"
    (`../gu_audit_2026-10-26/working/A_manuscript.txt` l.283–284) [R, uncommitted].
- **Clause (a) gives (b)'s continuity** [A].
  - Under (R) the bundle over the jet space is smooth and SO₀(1,n−1)-equivariant, so the stabiliser of a jet acts
    continuously on its fibre (LN l.57–60).
  - In class B the isometries act through their natural lift to frames (LN l.61–62), which is continuous.
  - So (b) can fail only where (a) fails, and in the differentiable-at-η part of that region Lemma W (§2.3) removes
    the need for (b).

### 2.3 Clause (b): wild structure groups (Lemma W)

**Lemma W** [A]. Let ω be a metric-natural connection (LN §1) with structure group G. Make no assumption on the
number of components of G or on the continuity of the lifted isometries. Suppose:
- (W) the adjoint image Ad(G) ⊂ GL(𝔤) preserves a positive-definite inner product on 𝔤.

(W) holds automatically when 𝔤 is compact semisimple, since Ad(G) ⊂ Aut(𝔤) preserves minus the Killing form. That
covers su(4), su(2)_L, su(2)_R and their sum. When 𝔤 is compact semisimple plus a centre of dimension at most one, for
instance u(1)_{B−L} on its own, (W) can be dropped (step 2).

Then, on Minkowski, de Sitter and universal anti-de Sitter space (n ≥ 3):
- ω is flat;
- P ≅ X × G, with ω the product connection;
- each isometry h acts on P by (x, g) ↦ (hx, c(h)g), with c(h) in the centraliser of G₀ in G, so it acts trivially
  on 𝔤.

On every spacetime locally isometric to one of them, ω is flat. This is LN Theorem A's conclusion, with "the isometries
act trivially on the fibres" weakened to "act through elements that commute with G₀".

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
- **For the Pati–Salam factors clause (b) is redundant.** Theorem A's flatness and triviality hold for every
  structure group with Lie algebra su(4), su(2), their sum, or u(1), whatever its components and its lift.
- **Proposition 1 covers wild groups.** H3N's Proposition 1 uses its hypothesis (P1) only through A_η = 0 and "The
  Lorentz group acts trivially on 𝔤", and its step 1 "holds whatever the lift of the isometries to the bundle"
  (H3N l.127–132). Lemma W supplies both. So for a wild group, a rule differentiable at η still has at most two
  fixed Lie-algebra directions, none static, and a local one has F⁽¹⁾ = 0.
- **Outside the target** [A]. An abelian 𝔤 of dimension two or more can fail (W). An example is ℝ⁶ with a component
  group that acts on it as the Lorentz adjoint, carrying the discrete topology. Such a G has no positive-definite
  Ad(G)-invariant form, so a G-invariant Yang–Mills term is indefinite or absent: H0a fails, as in NG-G3. It is not a
  Pati–Salam factor either.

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
    order. Epstein–Thurston, Proc. London Math. Soc. 38 (1979) 219–237, show regularity follows from the other axioms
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
- As with H3's non-local rules (BP l.854), the door reduces to H5. H5 is data for SU(3)_c and SU(2)_L, and through LR
  parity (𝒦3) and the Pati–Salam phase a premise for SU(2)_R and B−L (H3N l.100–105; BP l.956–958).
- The steps:
  - differentiable at η: Proposition 1(c) [R, refereed];
  - wild groups: Lemma W [A, refereed here];
  - not differentiable: no linear field strength, and C2 [R; definitional, H3N l.75–76]. This sub-case closes by
    definition, with no informative criterion available (§2.2).
- What would reopen it (§5): a gap in Lemma W, or a decision that a definitional closure does not count for the
  non-differentiable sub-case.

## 3. Door H7: the spin-two premises

### 3.1 What H7 is used for

- BP defines it as the three spin-two no-go theorems of `cor:separate` (BP l.188–193). The restatement states their
  conditions in the proof (RS l.1324–1330). For BDGH: massless, local, Poincaré-invariant, at most two derivatives,
  and a ghost-free Pauli–Fierz free limit. For Weinberg–Witten: massless, with a Lorentz-covariant conserved current.
  For Coleman–Mandula: an S-matrix.
- Its uses in the record (§1.1) are four:
  - NG-G2's "any other way" step and H6's second way (BP l.254–256, l.507–512);
  - `cor:separate` itself (RS l.1307–1333), and through it K1's "the bundle is separate from the fibre" (SPEC
    l.69–70) and the "separate gauge bundle" of input (vii);
  - ITL's horn 1 (ITL l.298–301);
  - FD §7's pointer P1 (FD l.197).
- All four are the same object: Pati–Salam acting on the metric's fibre V. Horn 1 acts on the fibre's spinor module,
  and ITL notes that this "must rotate the index a, that is, act on V" (ITL l.299).

### 3.2 What dropping it would have to deliver

- **For Tg.** Pati–Salam acting on V, so that the gauge group is the fibre's own compact frame group: the identified
  reading.
  - Input (vii) would lose its "separate gauge bundle" part.
  - Its "elementary gauge fields and declared kinetic terms" would stay. J1 says it "Would replace the declared
    kinetic terms of input (vii). The separate bundle itself is kept (K1)" (SPEC l.229–230). Replacing the kinetic
    terms is NG-G1's job, and §2 closes H4.
- **For Tv.** ITL's horn 1, a Y¹⁴ trace on the fibre's own spinor module that sees the vacuum bit, would reach the
  Majorana vacuum, input (i).
- **For the sector question.** FD's P1, a sector weight that sees how a sector acts on gravity's polarisation space
  (FD l.171–176, l.197), would reach the declared sector, again input (i).

### 3.3 Lemma F: a Pati–Salam action on the fibre is a frame

**Lemma F** [A; checks F1–F4].
- (i) Let H be a connected compact Lie group and π: H → GL(V) a non-trivial linear action on the fibre
  V = Sym²(T*ₓX). Then π(H) is not normalised by ρ_V(SO₀(1,3)): some Lorentz transformation moves it.
- (ii) Let a compact gauge group G act on V at x through π_x: G → GL(V), which may depend on other fields, covariantly:
  - a gauge transformation changes π_x by an inner automorphism of G, so it leaves the image π_x(G) unchanged;
  - a Lorentz transformation Λ at x changes π_x to ρ_V(Λ) π_x ρ_V(Λ)⁻¹.

  If the dynamics and the vacuum are Lorentz-invariant (H0b), up to gauge transformations, then G₀ acts trivially on V
  in the vacuum.

*Proof of (i).*
- Suppose every ρ_V(Λ) normalises π(H). Then conjugation is a continuous action of the connected group SO₀(1,3) on the
  compact connected group π(H) by automorphisms.
- It fixes the identity component of the centre, a torus, because a torus's automorphism group is discrete.
- On the derived group, which is compact semisimple and characteristic, it acts through Aut₀ = Inn, a compact group.
  By LN Lemma 1 in its group form (LN l.71–73), that action is trivial.
- So ρ_V(SO₀(1,3)) centralises π(H), and the Lie algebra of π(H) lies in the commutant of ρ_V(so(1,3)) in gl(V).
- That commutant is span{P₁, P₉}, where P₁ and P₉ are the projectors onto the trace line and the traceless 9 (checks
  F1 and F2; BP l.499–500, "in gl(V) it is abelian").
- The group it generates is {e^a P₁ + e^b P₉}, isomorphic to ℝ², whose only compact connected subgroup is trivial. So
  π is trivial. ∎

*Proof of (ii).*
- The image π_x(G₀) is gauge-invariant and Lorentz-covariant.
- In a vacuum invariant under Lorentz up to gauge, the image therefore satisfies ρ_V(Λ) π_x(G₀) ρ_V(Λ)⁻¹ = π_x(G₀) for
  every Λ. A compensating gauge transformation does not move the image.
- By (i), π_x is trivial on G₀. ∎

**Lemma G** (H9N's gauge-plane argument, for the whole group) [A; check G1]. Let a connected compact group H act
linearly and pointwise on the metric fluctuation h, unbroken, in a theory whose linearised gauge symmetries include
the diffeomorphisms h → h + k ⊙ ξ. Then H acts trivially on V. Lorentz invariance of the vacuum is not used.
- *Proof.* H acts pointwise, so it commutes with translations and keeps the momentum k. Closure of the linearised gauge
  algebra then needs H to map each pure-gauge plane N_k = {k ⊙ ξ} into itself: a commutator of an H transformation with
  a diffeomorphism is a field-independent shift at momentum k, and the only such gauge shifts are those in N_k. The
  maps that preserve every null gauge plane are the scalars: check G1 finds the common stabiliser in gl(V) of twelve
  null gauge planes to be one-dimensional and equal to the scalars, and scalars preserve every plane. A compact
  connected group of scalars is trivial. ∎
- H9N gave the argument for the observer's involution θ, which lies in K: "θ ∈ PS would have to preserve every gauge plane N_k. The
  stabiliser of one gauge plane is a parabolic subgroup with Levi factor GL(4) × SO(2), not K (MR §7) ... It is not
  one of the charged-graviton theorems (BDGH, Weinberg–Witten)" (H9N l.174–177; MR l.284–285). Lemma G covers every
  embedding of a compact group in gl(V), the gl(V) embeddings of FD l.295–297 included.
- Scope: an unbroken group acting on h alone. If H also acts on other fields that diffeomorphisms shift, such as a
  frame field, the condition becomes one on the joint gauge planes, which is not computed here.
- The old-ideas audit already named "the linearised-diffeomorphism argument" as one of the two clauses that carry the
  charged-graviton fact's weight, with BDGH the other, and Weinberg–Witten neither (`../old_ideas_audit_2026-10-25/
  working/kill_audit_K1_killers.txt` l.200–204).

**Remarks.**
- **Record precedents.** Each of the following is a narrower form of Lemma F or Lemma G, and none reached the door
  table:
  - FD's observer row (FD l.262);
  - OA's working arguments G6, for the soldering's σ (G_report l.289–292), and G2, "H7's real door is CM evasion"
    (G_report l.50–53);
  - H9N's gauge-plane argument (H9N l.174–177);
  - the old-ideas audit's "Choosing K (a maximal compact of SO(6,4)) needs an observer polarisation"
    (`../old_ideas_audit_2026-10-25/working/kill_audit_K1_killers.txt` l.206).
- **The record's majorant row is the special case.** For an action inside so(V, G_λ), π(H) lies in the maximal compact
  subgroup fixed by a majorant. The record's "a non-Lorentz-commuting PS action on V needs a pointwise majorant, i.e.
  a frame field" (FD l.262) is (i) for that case. The commutant in so(V, G_{−1/2}) is 0 (check F3, `prop:centraliser`).
- **Test FPS's Part V is an instance.** "The only Lorentz-invariant symmetric tensor is η_μν, so ⟨σ^A_μν⟩ = T^A η_μν"
  (FPS l.82), and "the Lorentz-invariant vacua have rank ≤ 1" (FPS l.32, l.96–98), so the soldering cannot keep both
  Lorentz invariance and a PS action on V. FPS also found that no element of gl(V) preserves the Fierz–Pauli form at
  its four momenta (FPS l.87–88).
- **Compensators from a larger group.** A gauge transformation that could move the image would come from a larger
  group acting on V. If that group is compact, (ii) applies to it. If not, it is H2's door: gauged SO(6,4) has ghosts
  (BP l.437–441, NG-G3).
- **Frames from the metric or from matter.** Frames built from curvature give nothing in the flat vacuum: "the Ricci
  eigenvector supplies a time direction only in non-vacuum regions" (BP l.447–448). Frames from matter fields belong to
  H3's first way, CLOSED (tested) (BP l.449–455).
- **Precedent** [L: citations checked by web search on 3 Nov; their content is not used]. (i) is elementary. It is
  the finite-dimensional kind of statement that preceded Coleman–Mandula: McGlinn, Phys. Rev. Lett. 12 (1964) 467;
  O'Raifeartaigh, Phys. Rev. 139 (1965) B1052.

### 3.4 What Lemma F does to each use

- **NG-G2 and H6's second way** close on H0b and H2. A PS action on V that does not commute with Lorentz is a
  Lorentz-breaking pointwise datum (Lemma F(i)). With a Lorentz-invariant vacuum and a compact gauge group, the whole
  gauge group acts trivially on V, whichever factors are broken (Lemma F(ii) does not use the breaking pattern). So
  H6's second way needs H0b or H2 dropped, whatever the spin-two dynamics. On the gauge-invariant graviton's own
  fibre, Lemma G closes it without H0b too, as H9N already did for θ.
- **`cor:separate`** follows the same way: given H0b and H2, Pati–Salam cannot act on the fibre, so the bundle is
  separate. BDGH and Weinberg–Witten are not needed for that step.
- **ITL's horn 1** closes on H0b and H2: in it PS acts on V (ITL l.299). The trace also faces N3, since frames act
  within orbits (LR l.153–164).
- **FD's P1** closes too: in the separated reading "sectors do not act there" (FD l.210), and Lemma F says no
  Lorentz-invariant theory with a compact gauge group can make them act there.
- **The loop's "identified reading only" verdicts** (VBL X140; RS l.2335–2336) stay closed without H7: the identified
  reading needs a frame (Lemma F).
- **What H7 alone still covers.**
  - A spin–flavour symmetry that acts on the S-matrix, momentum by momentum: FD l.292–293's "Gürsey–Radicati-type
    spin-flavour symmetry, which is exactly what Coleman–Mandula forbids". It is not a pointwise action on a field
    fibre, so Lemma F does not reach it. No record route uses one. A single massless graviton gives it no room anyway
    [A]: at each momentum it has two helicity states, on which Lorentz transformations act by different phases, so a
    symmetry that commutes with them is abelian, and su(4) has no non-trivial two-dimensional representation. Colour on
    massless gravitons needs several species, which is BDGH's case.
  - Internal-colour spin-two content, §3.5.
- **Graviweak** [I]. Whatever the mechanism of Nesti–Percacci's evasion of Coleman–Mandula, in a Lorentz-invariant
  vacuum with an unbroken compact weak group Lemma F(ii) leaves that group acting trivially on V. So the evasion
  cannot reopen an H7 route. The record's complexification leg (RS l.1418–1419) stands separately.

### 3.5 The sub-doors as content

By Lemma F, in a Lorentz-invariant vacuum any Pati–Salam charge of spin-two fields sits on a species index. For n
copies of Sym²T*, the commutant of ρ_V ⊗ 1 is gl(n) ⊕ gl(n), acting on the species index separately on the trace and
traceless parts [A]. That is extra content in the separated reading, and it acts on no fibre. Each row below is
graded as content.

| sub-door | grade | reason |
|---|---|---|
| PS on the observed graviton's fibre (H6's second way) | **CLOSED (theorem), given H0b and H2** (3 Nov; was "CLOSED, given H7") | Lemma F (§3.4); on the gauge-invariant graviton's fibre also Lemma G, without H0b. The corner that drops H0b is below |
| σ's Fierz–Pauli branch | **CLOSED (tested; Part V exact)**, unchanged | FPS l.20–53; FD l.313. Part V is an instance of Lemma F, as OA's G6 anticipated (G_report l.289–292) |
| massive towers (KK, strings) | **MODEL-BUILDING**, unchanged | FD l.312; FPS l.231–239. The record's instances are Kaluza–Klein: healthy on the declared Riemannian S⁵ × S³ (`../../RESULTS_2026-09-27_kk_thresholds.md` l.71; `../../RESULTS_2026-09-27_flux_vacuum_stability.md` l.116), tachyonic on the bundle's own (5,3) class (Test KS, EXIT S). They are H11†'s content (BP l.864) and open no route of their own |
| higher-derivative PS-charged spin two | **CLOSED (theorem), given H0a** (was UNTESTED) | [A] Around flat space each species has a spin-two kinetic operator P(□) with P a real polynomial. If P has degree ≥ 2 and simple real roots, the residues of 1/P alternate in sign, so at least one pole is a ghost (or a tachyon). Complex roots are Lee–Wick pairs and repeated roots dipoles; neither is a healthy particle. Stelle's massive spin two is the neutral instance (FD l.259). A fakeon or Lee–Wick reading is H0a's own door, CLOSED (tested) for the forms the record tried (BP l.805–811), not tried for spin two. The record's one higher-derivative sector proposed as gravity's ultraviolet is neutral (`../qg_bundle_scoping_2026-10/NOTE.md` l.434–442), and Maldacena's boundary-condition removal of the ghost "has no internal-multiplet analogue" (`../constraint_sector_2026-10-27/working/B_literature.txt` l.103–111, from memory). On gravity's own fibre, R6 applies as well (SPEC l.411–437) |
| non-local PS-charged spin two | **MODEL-BUILDING / CLOSED as a source of numbers** (CR l.740–741; was "UNTESTED, with no candidate") | The record's candidate is Konstein–Vasiliev higher-spin gravity with matrix factors (CR l.724–741) [R; L secondary]. Its colour is internal, commuting with the AdS₄ isometries, as Lemma F requires. "K1 fails (no separated PS bundle); J9 (Λ > 0) fails for unbroken AdS₄; R5: nothing fixed survives the breaking." In flat space the record cites soft theorems against a massless spin two "carrying non-abelian charge" (Weinberg 1964; Porrati 2008; `../design_report.md` l.29), and its audit notes that "Escapes from that theorem need higher-spin towers or non-flat backgrounds" (`../old_ideas_audit_2026-10-25/working/kill_audit_K1_killers.txt` l.205). Konstein–Vasiliev uses both. The flat-space no-go theorems are S-matrix statements, which do not assume a local Lagrangian (Bekaert–Boulanger–Sundell, Rev. Mod. Phys. 84 (2012) 987, abstract checked) [L]. BGKM's single-form-factor gravity, the record's one non-local spin-two object, is PS-neutral (SPEC l.413) |
| other PS-charged spin two in the record | as graded there | The gauge–Higgs reading of Geometric Unity gives a PS-charged spin-2 multiplet in the separated reading and the charged graviton in the identified one: "Either way it is closed" (`../gu_audit_2026-10-26/NOTE.md` l.47–49; uncommitted) |

**The corner that drops H0b as well** [R + A]. H0b's tuned escape (c₃ = −c₁) is "at best OPEN-GENERIC: it buys only
the polarisation" (BP l.821). With a tuned frame field and H7 dropped, Pati–Salam could act on V relative to the
frame. That is the identified reading, which the record excludes (BP l.508). CGB row 1 gives two reasons: "zero Lorentz
centraliser, so PS would colour the graviton (BDGH, Weinberg-Witten, Coleman-Mandula); an orienting frame has c1 ~
1e-9..6e-6 against |c13| <= 1e-15" (`../dynamics_options_2026-10-13/working/C_gauge_bundle.txt` l.29–31). Three
closures reach the corner without H7:
- H9N's gauge-plane argument (H9N l.174–177) does not use Lorentz invariance, so it closes the K-embedding here as well.
- Lemma G closes every compact embedding acting on h alone.
- A frame field that diffeomorphisms shift is outside Lemma G's scope. There FD §8.3's data argument applies given (P),
  that the PS acting on V acts on matter only through internal indices (FD l.284–287). (P) is Coleman–Mandula's content
  for the matter sector, read off QCD, so only that last piece of the corner still uses H7.

### 3.6 Grade

**H7: CLOSED (theorem), given H0b and H2.**
- Every route the record closes with H7 is a pointwise Pati–Salam action on the fibre. Lemma F closes each of them
  given H0b (CLOSED (data)) and H2 (CLOSED (theorem)), whatever the spin-two dynamics. This parallels the H6 row,
  "CLOSED (theorem)" with "charged graviton, given H7" (BP l.857).
- On the gauge-invariant graviton's own fibre, Lemma G (with H9N) closes the same routes without H0b.
- The sub-door rows of §3.5 are content grades. The weakest of them, the towers, is MODEL-BUILDING and is H11†'s
  content. None of them moves an input.
- What would reopen it (§5):
  - a gap in Lemma F;
  - the author dropping H0b, together with a frame field that diffeomorphisms shift, which lands on the identified
    reading's last piece (FD §8.3, given (P));
  - a route that uses an S-matrix spin–flavour symmetry, which is Coleman–Mandula's own domain.

## 4. Screens

The entry test is SPEC's K1–K4, J1–J9 and R1–R6 with the companion screens S1–S5 (SPEC l.59–175, l.217–231,
l.375–452), NC's N1–N8 as OA corrected them (BP §9.2), and BS's three traps (BS l.21–31). Most of them concern the
vacuum, so they apply only where a door reaches it.

| screen | H4 | H7 |
|---|---|---|
| K1 (separate bundle, elementary connection) | the route would replace K1's "elementary" by "natural"; no route exists | the identified reading drops K1's "separate"; Lemma F excludes it given H0b and H2. CR §3.10's candidate fails K1 (CR l.738) |
| K2 (strict) | — | does not decide: PS-charged spin two is K2-admissible (FPS l.278); for Konstein–Vasiliev "K2 can hold" (CR l.733–734) |
| K4 and R6 | — | higher-derivative terms on gravity's own fibre move the minimal-gauge metric off G_{−1/2} unless of R6's three forms (SPEC l.411–437). On a species index, R6 does not apply |
| J1 (couplings and content) | the target. None | the identified reading charges the graviton, against J1 and S1 (SPEC l.222–224, l.449) |
| J9 (Λ > 0) | — | fails for the non-local candidate, which needs AdS₄ unbroken (CR l.738–739) |
| R1, Trap 1 | not engaged: the connection has compact type | "If it uses a majorant, is the majorant gauge or physical?" (SPEC l.380–381). Lemma F answers it in general: physical means a frame (H0b), gauge means a non-compact gauge group (H2, NG-G3) |
| R2, Trap 2 | — | engaged only by horn 1, a fermion trace; ITL's horn-2 analysis and the lock apply there |
| R3, Trap 3 | the metric would have two jobs, graviton and gauge field; C2 is that relation failing | BS's first Trap-3 row: "gauge bundle = the metric-fluctuation bundle V \| the graviton carries PS charge \| excluded" (BS l.171) |
| R4 | — | — |
| R5 (both clauses) | the count does not fall, and there is no construction to predict anything | the count does not fall. Internal-colour spin two predicts nothing generic PS lacks: "any PS or SO(10) model with such a 10-plet shares it" (FPS l.242) |
| S4 (genericity) | — | the internal-colour content is generic |
| S5 (what it costs) | — | declared fields: a tuned frame, or extra spin-two multiplets |
| N1 (an internal carrier) | consistent: the metric supplies no carrier | consistent: no Lorentz-covariant datum gives a PS action on V (Lemma F; NC l.57) |
| N3 (a coupling, not a frame) | — | horn 1 and P1 would need a frame, which acts within orbits (LR l.153–164) |
| N8 (no supersymmetric or asymptotically free rigidity) | — | supersymmetry is one of Coleman–Mandula's escapes, but the graviton stays an R-singlet (BP l.518), and strict K2 with K3 leaves only N = 8, "which has no chiral matter and contradicts K3" (`../door_h8_unitary_reps_2026-10/NOTE.md` l.464–468; OA l.357; NC §2.4) |
| N2, N4–N7 | not engaged | not engaged |

Nothing survives.

## 5. No kill test; what would reopen each door

Nothing survives the screens, so no protocol is frozen. Each door would reopen as follows, with the first check to
make:
- **H4.**
  - A gap in Lemma W would reopen clause (b) for wild groups only. Proposition 1 would still cover tame groups. First
    check: step 2's eigenvalue argument, and the claim that Proposition 1 uses (P1) only through A_η = 0 and the
    trivial Lorentz action on 𝔤.
  - If the author rejected C2 as a criterion (OA's point that it "would equally close NG-G1's local door"), the
    non-differentiable rules would be UNTESTED. Prior: nil, since no such rule is known and every one would have to
    give smooth connections without a linearisation (§2.4).
- **H7.**
  - A gap in Lemma F would return H6's second way to "CLOSED, given H7" off the graviton's own fibre. Lemma G and H9N
    would still close it on that fibre. First check: the claim that an action defined through other fields changes
    only by inner automorphisms under gauge transformations.
  - If the author dropped H0b and accepted a tuned frame field that diffeomorphisms shift, the corner is the
    identified reading's last piece. It is EXCLUDED in the record, and FD §8.3 closes it given (P). First check: Lemma
    G's condition on the joint gauge planes of h and the frame field.
  - A route built on an S-matrix spin–flavour symmetry would face Coleman–Mandula directly. None is known.

## 6. Limits

- Lemma W, Lemma F and Lemma G are short arguments made here [A]. They were refereed once, here, and are not in LN,
  H3N or the restatement. Lemma F and Lemma G generalise arguments the record has in narrower forms (§3.3, Remarks).
- The checks recompute facts exactly; they test nothing new.
  - `working/lemma_f_checks.py` recomputes a record fact: the commutant dimensions 2 and 0, and the inertia (6,4).
  - `working/gauge_plane_check.py` extends H9N's: the common stabiliser of twelve null gauge planes is the scalars. A
    stabiliser of fewer planes contains the stabiliser of all of them, and scalars preserve every plane, so twelve
    suffice for G1's conclusion.
- Lemma G is for an unbroken group acting on h alone; with a frame field that diffeomorphisms shift, the joint
  condition is not computed.
- C2 is definitional (H3N l.75–76; its referee's S4). For rules that are not differentiable at η, the physically
  informative criteria C1 (a static field) and C3 (the full algebra) are not established, because there is no
  linearisation.
- Lemma F concerns pointwise actions on a finite-dimensional field fibre. S-matrix-level spin–flavour mixing is
  Coleman–Mandula's content and is not reached (§3.4).
- The higher-derivative row uses the tree-level residue-sign argument around flat space. A fakeon or Lee–Wick
  prescription is H0a's door, which the record has tested for the gauge-sector lock but not for spin two.
- The literature items are from abstracts or secondary sources, as marked. Konstein–Vasiliev's matrix factors come
  from secondary sources only, here as in CR (CR l.1055–1056).
- Nothing here touches H10, the last untested door.

## 7. Referee and dispositions

[to be added after the referee]

## 8. PROPOSED_EDITS (dated record notes; drafted, not applied)

*None of these is applied. Line numbers are those of 3 Nov, in files that other sessions are editing, so each target
is also given by its anchor text. Paths inside the drafted notes are written as they would read from the target's own
folder.*

### 8.1 BP door table, row H4 (BP l.855)

Replace the row
`| H4 regularity | non-smooth rules; wild groups | not examined | UNTESTED |`
with
`| H4 regularity | non-smooth rules; wild groups | not examined. 3 Nov (doors H4/H7 scoping, refereed): a rule differentiable at η has F⁽¹⁾ = 0 whatever its order or class (door H3 note, Prop. 1(c)); Lemma W makes clause (b) redundant for every PS factor, whatever the components and the lift, so Prop. 1 covers wild groups; a rule not differentiable at η has no linear field strength and, like every functional of the metric, no quanta of its own (door H3 note, C2). The door reduces to H5 | CLOSED (data), given 𝒦 (3 Nov; was UNTESTED) |`

### 8.2 BP door table, row H7 (BP l.858)

Keep the row's text up to "higher-derivative and non-local still not examined", then add, and change the status cell:
`3 Nov (doors H4/H7 scoping, refereed): every record use of H7 (NG-G2's "any other way", cor:separate, the indefinite-trace lemma's horn 1, FD §7's P1) is a PS action on the fibre V. By Lemma F no non-trivial compact action on V is normalised by the Lorentz image, so with H0b and H2 PS acts trivially on V, whatever the spin-two dynamics; on the gauge-invariant graviton's fibre the door H9 note's gauge-plane argument, extended to the whole group (Lemma G), does it without H0b. PS-charged spin two is then internal-colour content: higher-derivative, a ghost (H0a); non-local, the creative round's Konstein–Vasiliev candidate, MODEL-BUILDING / CLOSED as a source of numbers (its §3.10) | CLOSED (theorem), given H0b and H2 (3 Nov; was UNTESTED) |`

### 8.3 BP counts (after the 31 Oct update, BP l.904)

Add:
"*Updated 3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed): H4 moves from UNTESTED to CLOSED (data),
given 𝒦, and H7 from UNTESTED to CLOSED (theorem), given H0b and H2. The counts become: closed 19 (theorem 8, adding
H7; data 5, adding H4; tested 6); MODEL-BUILDING 8; OPEN-GENERIC 4; UNTESTED 1 (H10, low prior). If §3.2 item 5's
criterion is dropped: closed 18 (theorem 7) and OPEN-GENERIC 5.*"

### 8.4 BP §9.3 (BP l.1321–1332, l.1351)

- After "No item below has a result in the record that lowers the input count. The untested doors are unrated."
  (l.1321): "*3 Nov: H4 and H7 are now graded (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed), so the one
  untested door left is H10, rated low prior (§3.2 item 4). Neither grade lowers the input count.*"
- After "H4, non-regular rules; clause (b) is unexamined." (l.1324): "*3 Nov: CLOSED (data), given 𝒦. Differentiable
  rules have F⁽¹⁾ = 0 (door H3 note, Prop. 1(c)); clause (b) is redundant for the PS factors (Lemma W); rules not
  differentiable at η have no linear field strength and no quanta of their own (C2). H4 leaves this list.*"
- After the H7 item's 29 Oct note (l.1326–1328): "*3 Nov: CLOSED (theorem), given H0b and H2 (Lemma F). Every record
  use of H7 is a PS action on the fibre, which a Lorentz-invariant vacuum with a compact gauge group does not allow,
  whatever the spin-two dynamics. The higher-derivative row leads into H0a (a ghost); the non-local row has the
  creative round's candidate, Konstein–Vasiliev, MODEL-BUILDING / CLOSED as a source of numbers
  (`../creative_round_so10_2026-10-29/NOTE.md` §3.10). H7 leaves this list.*"
- After the ITL residue "H7, for horn 1." (l.1351): "*3 Nov: horn 1 closes given H0b and H2 as well (Lemma F).*"

### 8.5 START_HERE, "What stays open" (SH l.1009–1012)

After the last 3 Nov note on l.1012, add:
"*3 Nov: doors H4 and H7 are graded (`spectral_route_2026-09/notes/doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed;
neither lowers the input count). H4 is CLOSED (data), given 𝒦. H7 is CLOSED (theorem), given H0b and H2: every route
it guarded is a PS action on the metric's fibre, which a Lorentz-invariant vacuum with a compact gauge group does not
allow (Lemma F). Its 29 Oct sub-grades from Test FPS stand (σ's Fierz–Pauli branch CLOSED (tested); massive towers
MODEL-BUILDING). The one untested door left is H10, rated low prior.*"

### 8.6 OA (relevant: it corrected H7's stated reason)

- After §4 item 3 (OA l.352–359): "*3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed): H7 is now graded
  CLOSED (theorem), given H0b and H2, on a reason that does bear on massive, higher-derivative and non-local
  PS-charged multiplets. Every record use of H7 is a PS action on the fibre, which Lemma F excludes in a
  Lorentz-invariant vacuum with a compact gauge group. The multiplets themselves are internal-colour content: σ's
  Fierz–Pauli branch CLOSED, towers MODEL-BUILDING, higher-derivative a ghost (H0a), non-local MODEL-BUILDING / CLOSED
  as a source of numbers.*"
- After "the zero centraliser (NG-G2, given H7);" (OA l.40): "*3 Nov: NG-G2's physical step also holds given H0b and
  H2 alone (Lemma F, `../doors_h4_h7_scoping_2026-11-03/NOTE.md` §3.3).*"

### 8.7 Further places (optional; the same wording, or a pointer)

- BP §2.1, H4's door (l.491, "**Status: UNTESTED.**"): the 8.4 H4 note.
- BP §2.2: H6's second way (l.512, "**Status: CLOSED, given H7.**"): "*3 Nov: also given H0b and H2 alone (Lemma F),
  and, on the gauge-invariant graviton's fibre, by diffeomorphism invariance alone (the door H9 note's gauge-plane
  argument, l.174–177, which this row never cited; Lemma G).*" H7's door (after l.532): the 8.4 H7 note.
- BP door table, row H6 (l.857, "charged graviton, given H7"): the same pointer, in a dated note.
- BP §1.4, corollary (iii) (l.369, "dropping H6 one way runs into H7"): "*3 Nov: and, by Lemma F, into H0b and H2.*"
- BP §3.2, items 2 and 3 (l.914–920): "*3 Nov: answered (…); H4 / H7 leave this list.*"
- BP §3.2, "Closed only by an argument, an unrefereed lemma, or a premise" (l.943–952): at the H6 line, "*3 Nov: H6's
  second way now closes on H0b and H2 by Lemma F, without H7's dynamical premises*". Add a 3 Nov line: H4, through the
  door H3 note's Proposition 1(c), Lemma W and C2; and H7, through Lemma F. Both lemmas are refereed only in the doors
  H4/H7 note.
- BP counts elsewhere: §0 item 3 (after l.97), §8's "Still open" (l.1176), §9's "What stays" (l.1226).
- BP §6 (l.1080, "H4's clause analysis" among the unchecked [I] steps): "*3 Nov: checked and refereed in the doors
  H4/H7 note.*"
- FD §8.4 (FD l.314–315, l.321–323): the higher-derivative row (CLOSED (theorem), given H0a), the non-local row (CR
  §3.10's candidate and grade) and "H7 stays UNTESTED" (now CLOSED (theorem), given H0b and H2). CR's own proposed FD
  line (CR l.1080–1082), not applied so far, could go in with them.
- ITL l.68 and l.340 ("Horn 1: CLOSED (theorem), given H7"): "*3 Nov: or given H0b and H2 (Lemma F).*"
- H3N §0 (l.43–45) and §6 (l.282–284), NC §3 (l.192), LR §1 (l.55), and LN §4's scope list (l.223, "non-regular rules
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
- RS `cor:separate`'s proof, and BS's first Trap-3 row, could rest on Lemma F (given H0b and H2), or on H9N's and
  Lemma G's gauge-plane argument, instead of on BDGH and Weinberg–Witten. That is a paper edit, for the author.
- OA's working argument G2 ("H7's real door is CM evasion", G_report l.50–53) was judged SOUND there (l.198) but never
  reached OA's NOTE or BP. This note supersedes it, but the author may want it cited where H7 is discussed.
- OA's G report lists the places downstream that write "EXCLUDED" without "given H7" (OA `working/G_work/G_report.txt`
  l.193–196). After this note their verdict holds given H0b and H2 (Lemma F), or by diffeomorphism invariance on the
  graviton's fibre (Lemma G). So the precision issue OA flagged changes its condition, not its verdict.

## 9. Files

| file | content |
|---|---|
| `NOTE.md` | this note |
| `SUMMARY.md` | the short summary for the author |
| `working/lemma_f_checks.py` | exact checks F1–F4 (sympy) |
| `working/lemma_f_checks_run1_output_import_error.txt` | run 1, stopped: sympy is not importable under `python -I` here |
| `working/lemma_f_checks_run2_output.txt` | run 2, ALL PASS |
| `working/gauge_plane_check.py`, `working/gauge_plane_check_run1_output.txt` | check G1 (sympy), run 1, ALL PASS |
| `working/sweep_A_loop_rs.txt`, `working/sweep_B_notes.txt` | the two record sweeps |
| `working/referee.txt` | the referee's report |
