# Audit of the dynamics obstructions: do they apply, and was anything closed by mistake? (28 October 2026)

*The author's request (28 Oct): "our work on the dynamics has stalled - we have hit a number of obstructions. we should
audit these obstructions to ensure they actually apply, and that we havent mistakenly closed off a bunch of options by
mistake." Then: "Referee, then apply."*
- *Three audits against one brief (`working/BRIEF.txt`):*
  - *the UV and string obstructions, by this session (`working/U_work/`);*
  - *the vacuum side, by an independent auditor (`working/V_work/V_report.txt`);*
  - *the gauge side and the screens, by a second independent auditor (`working/G_work/G_report.txt`).*
- *This session checked every claim in §0 at source. An independent referee then read the note against the record
  (`working/referee.txt`: 3 MUST-FIX, 17 SHOULD-FIX and 20 MINOR items; all accepted, §9). This version applies them.*
- *The corrections in §6 were applied to the record on 28 Oct as dated notes, the record's usual form. A few status
  cells in BP's door table also changed. Committed 685e0fa and pushed on 28 Oct.*
- *Not redone here:*
  - *which premise each kill rests on, and what K2′ reopens (`../premise_audit_2026-10-25/`);*
  - *the ~60 monolith ideas (`../old_ideas_audit_2026-10-25/`).*

  *This audit asks something else: is each obstruction correct, and does every place that cites it stay inside its
  hypotheses?*
- *Aliases (paths from `notes/`):*
  - *BP = `dynamics_blueprint_2026-10/NOTE.md`; SPEC = its `SPEC.md`; PA = `premise_audit_2026-10-25/NOTE.md`;*
  - *NC = `necessary_conditions_2026-10-28/NOTE.md`; FD = `framework_design_2026-10-26/NOTE.md`;*
  - *LR = `dynamics_last_round_2026-10-27/NOTE.md`; DN = `door_h22_sector_selection_2026-10/NOTE.md`;*
  - *NGE = `ng_v5_sector_energetics_2026-10-15/NOTE.md`; NAS = `nonadditive_spectral_2026-10/NOTE.md`;*
  - *H8N = `door_h8_unitary_reps_2026-10/NOTE.md`; PSL = `partner_slope_lemma_2026-10-25/NOTE.md`;*
  - *VBL = `vacuum_bit_loop_2026-10/`, with CS5 = its `working/C_screens.txt`;*
  - *P2, P4 = `missing_ingredients_2026-09-22/working/P2_qft.md`, `P4_referee.md`;*
  - *RO = `rankone_orientation_2026-10/NOTE.md`; BT = `bidoublet_tilt_2026-10/NOTE.md`;*
  - *HLC = `heterotic_level4_count_2026-10/NOTE.md`; K2N = `k2_uv_screen_2026-10-11/NOTE.md`;*
  - *CS = `constraint_sector_2026-10-27/NOTE.md`; KKQ = `kk_repair_2026-09-27/working/quotient_running.py` and its
    output; RS = `restatement_paper/restatement.tex`.*
- *Tags: [R] record, file:line; [C] computed here; [A] short argument here; [I] inference.*
- *The reports cite scratchpad paths `...\scratchpad\obstruction_audit\<X>_work\...`. In the repo each one is
  `working/<X>_work/...`. The referee's re-runs and its check script are `working/referee_work/`.*

## 0. Short answer

1. **The obstructions themselves hold.** No error was found in the theorem and computation layer:
   - the Lorentzian naturality theorem (NG-G1) and the door-H3 non-local rules;
   - the zero centraliser (NG-G2, given H7); *3 Nov: NG-G2's physical step also holds without H7, given 𝒦 (Lemma G) or given H0b and H2 (Lemma F) (`../doors_h4_h7_scoping_2026-11-03/NOTE.md` §3.3).*
   - Trap 1 for finite multiplets (NG-G3), and door H9's centre theorem;
   - K(E10) level parity (NG-G4);
   - `prop:schur`, `prop:notree` and `prop:doublet`;
   - `thm:lock`, re-derived by hand and checked numerically: in 203 random cases with a rank-one preference, π_f < 0
     somewhere below 2m_R every time (`V_work/v2_lock_check.py`);
   - the f₀ lock, KS-G4 and `prop:shapes`;
   - the H18 saddle, the charge bit (NG-V2), NG-V3 and NG-V4;
   - strict K2's consequences: no N = 1 supersymmetry, no type II/I, the forced triplet carrier, and odd heterotic levels
     by HLC's level-matching theorem;
   - the TAF table, reproduced exactly;
   - the counting route, and the IKKT, causal-fermion, fourteen-direction and double-copy closures.

   Every cheap number recomputed matched: Cartan data, b-coefficients, twist counts and the Killing-form inertia.

   **One stated result is wrong.** BP l.300–301 says "η cannot cross zero along the flow (a U(8)-invariant hyperplane, to
   all orders)".
   - That part is labelled COMPUTED and argued, so the no-go's "must" list (BP l.340–342) is unaffected.
   - P4 graded the all-orders claim OVERSTATED on 23 Sep (P4 l.358–361). The invariant hyperplane a = 0 holds for the
     pure-scalar flow only, and the Majorana box acts at a = 0 at one loop (P2 l.355–358).
   - What holds is that η cannot cross zero towards the Li sign at one loop, given the spectral boundary data
     (y_M² = 8g², a(Λ) > 0). Gauge loops could drive the Li sign only if y_M² ≲ 5.7g² and a(Λ) ≤ 0.
   - This is P2's single-trace coefficient η = −4a. For the U(8)-breaking sextet coefficient that VBL's `TARGET.md`
     also calls η, the no-crossing statement is exact (§9 S7).

2. **What has drifted is the layer above the sources.** About twenty distinct issues, at more than fifty citing lines in
   BP, SPEC, START_HERE, PA, FD, LR, NC and the loop's screens, take one of three forms:
   - a result applied outside its hypotheses;
   - a correction made at source and never propagated (BP and SPEC were last changed on 24 Oct, so nothing from
     25–28 Oct had reached them);
   - a screen's verdict filed as "closed".

   The first draft of this note had the same failure once. It proposed adding N = 2 and N = 4 cases to NC's
   charged-supercharge list, and those representations are not G_PS representations. The referee caught it (§9 M1).

3. **The grades that change.** All of these were applied to the record on 28 Oct (§6).

   | item | filed as | grade now | why |
   |---|---|---|---|
   | H8, majorant reduction (coset, soldering) | CLOSED (tested): BP l.806 | MODEL-BUILDING | BP l.540 says "closed as a source of numbers", which is BP's own definition of MODEL-BUILDING (l.787). The coset's couplings are declared by CCWZ, and Check L is a supply-and-tuning rule. The soldering also gives up the separated reading that SPEC K1 requires; SPEC l.137–138 keeps the soldered SO(10) for Hyper-K anyway, a tension that predates this note. |
   | H14, elementary gauge fields | CLOSED (tested), "through the unrefereed lemma" | CLOSED (theorem) | The partner-slope lemma was refereed on 25 Oct and holds exactly for one sector (PSL). By the H9 precedent a refereed theorem makes the door CLOSED (theorem). This one is more closed, not less. |
   | H16, added fermions | "Any added fermion trace is closed by the lemma": BP l.680, 685, 815 | closed on the linear arena; MODEL-BUILDING on the cone, if the cone is an admissible arena (item 5(a)) | On the linear arena: at least 42 tachyons for added sectors y_B(H − cP₆H) on the 16's index space. On the cone: declared Yukawas, a sign-changing cutoff, a vacuum at the cutoff scale. This is PSL's own refereed proposal (PSL l.102), never propagated. |
   | J2 | "a 4D PS phase down to m_R ≈ 4.5 × 10¹³ GeV" | an admissible SU(2)_R × U(1)_{B−L} breaking at m_R, LR parity above it, SU(4) broken at some M_C ≥ m_R on the data line | §2 |
   | relaxation of η | closed via N6: NC l.77, 154–159 | untested; at most MODEL-BUILDING | N6 assumes fixed couplings, and a relaxion changes the coupling itself. *2 Nov: already scoped on 31 Oct as MODEL-BUILDING, no test (EU I2, `../early_universe_selection_2026-10-31/REPORT.txt` l.41–59; OA gap sweep Part 4).* |
   | gauge–Yukawa asymptotic safety | CLOSED: LR l.199 | closed for the content tested; untested at the full (10,1,3), low prior | Test SPS-0 is an SU(4)-only toy with one 10. FD l.581–583 lists the full (10,1,3) as a remaining low-prior option. *3 Nov: full content tested at fixed order: SPS-F-DEAD with residue (`../safe_ps_full_2026-11-02/REPORT.txt` §0).* |
   | constraint sector, half (II); holography | CLOSED; CLOSED-BY-RECORD (CS l.31, l.110; GBM l.87; the closed register's X133; CS5 l.229) | OPEN-GENERIC at best | The stated reason is the genericity screen S4. BP l.438–441 already grades holography OPEN-GENERIC. |

   **One more regrade is a premise call for the author, and was not applied:**

   | item | filed as | the question |
   |---|---|---|
   | H8, infinite towers, scalars | CLOSED (theorem): BP l.804; SPEC l.350–353; START_HERE l.567–570 | BP set this door's closing criterion in advance: "an unprotected tuning would close it" (BP l.860–861). H8N met it (H8N l.484–485), so CLOSED (theorem) is right by that criterion. The criterion is a naturalness criterion, though, and the record does not apply it to the separated reading, whose Higgs mass is equally unprotected (H8N l.56–57, l.484–488). If it is dropped as a screen, the door is OPEN-GENERIC, with a worse hierarchy than the separated reading (the towers add heavy coloured rungs). Naturalness is not part of the targets: Tv's "light up-type doublet" means the doublet ordering and D5's stability (`prop:doublet`; SPEC J3), and the electroweak tuning is a declared input in every reading (P2 l.381). |

   - **Counts.** BP's door counts after the applied changes are: closed 15 (theorem 6, data 4, tested 5),
     MODEL-BUILDING 9, OPEN-GENERIC 4, UNTESTED 4. If the H8 criterion is dropped: closed 14 (theorem 5), OPEN-GENERIC 5.
   - **None of these reopens a route that is specific to the bundle and lowers the input count.** On the record's other
     closures, each lands on OPEN-GENERIC or MODEL-BUILDING, or (H14) becomes more closed. So no batch of options was
     wrongly killed. But the map is less closed than its summaries say: it reads "closed, declared, or healthy but
     generic", not "closed or declared".

4. **Two statements in the 28 Oct necessary-conditions note need correcting before it is used as a screen.**
   - **N4 is wrong as worded, and §0 l.27 is overstated.** N4 says "the sign cannot come from unitary, loop-induced
     dynamics". §0 l.27 says "almost every dynamics we know is either blind to the orbit or prefers the democratic
     one".
     - N3 makes the bit the sign of η_eff. N4's reason, `thm:lock`, concerns a different sign: rank one against spread
       (the Li sign). Under NAS Fact 1's conditions, spectral functionals cannot see η_eff at all.
     - The record's frozen, refereed tests give η_eff the right sign in the mass-independent reading:
       - RO's verdict is POSITIVE, with a total one-loop tilt of 0.06–0.17 b, and the gauge sector carries the sign
         (RO l.30, l.42–45);
       - BT's bidoublet part is right for every positive regulator, at 1–7 % of b (BT l.24, l.58–59).
     - Under a positive momentum cutoff RO's total is −0.377 (RO l.90–91). So for the orientation half the obstruction is
       reading dependence and size, as START_HERE l.774–775 says ("the bit is the choice of reading", RO l.96–97). The
       Li sign and the light doublet stay declared.
     - NC l.62 reaches the same conclusion ("the sign is not the deep problem"), but its reason is Test J's
       product-form result.
   - **The depth obstruction is applied outside its class.**
     - It (k_u² ≥ 16Qd) is proved in the uniform exchange class: su(8), su(16) and Q9's family
       (`vacuum_su16_exchange_2026-10/NOTE.md` l.64–69; START_HERE l.776–780).
     - NC l.28–29 and l.59–64 apply it to a heavy (1,1,3), and call that alignment "sign-free", citing Test J. Test J's
       heavy field was the product-form precursor X, which strict K2 excludes.
     - On the strict-K2 linear arena a (1,1,3)-only exchange is colour-blind and needs a declared double trace
       (VBL ITER_04 l.43–47, l.318–327), so it fails before depth arises. The depth question is live only on the cone.
       *2 Nov (OA gap sweep, `../oa_gap_sweep_2026-11-02/REPORT.txt` Part 2): computed. With LR parity kept the
       potential is unbounded along the light doublet wherever it is the lighter, on every arena. On the cone (C2 or
       C3) without the triplet's parity partner, D5 is the tuned global minimum with the top doublet light for
       2b < c₃ < 4b: MODEL-BUILDING, conditional on (a).*

5. **Three premise questions for the author.**
   - **(a) Is the rank-one cone admissible under strict K2, as a constrained (10,1,3) ⊕ (6,1,1) field S = XXᵀ?**
     - The record answers both ways. TCS Prop. S3 (quoted at DN l.159–161) and RS (l.1556–1557: "The rank-one Majorana
       field S = XXᵀ of the declared vacuum is admissible") say yes. NAS §1 (l.27, l.47–51) says no: "every route lands
       on the linear arena".
     - The W_B results (Tests S-nu and S-nu-T, NGE's NO WINDOW) were computed with an elementary bulk X_R and X_L
       (NGE l.147–149). They reach strict K2 only through DN's [I] carry-over to the constrained S (DN l.163–166).
     - The answer moves the grades of H22† and H16 (on the cone). On NAS's reading those doors are more closed than BP
       says, not less.
   - **(b) J2's one-step form (§2).** The SM data allow a line of breaking chains. The one-step point is the menu-minimal
     choice, not a consequence of K1 and the data.
   - **(c) Is naturalness a screen?** It closes door H8 for scalars (above) and the soldering's route (Check L), but it is
     listed neither among the screens nor among the targets. If it is a screen, say so in SPEC §3. If not, the H8 scalar
     door is OPEN-GENERIC.

6. **Why the work is stuck (a reading [I]).**
   - The theorems close what they claim. Most of the closing since 7 Oct is done by the success criterion: derive the
     vacuum bit and lower the input count, without supersymmetry, under strict K2 at every mass.
   - Those are premises and screens. BP's vocabulary and PA label them correctly, but downstream they are rounded to
     "closed".
   - Under them the open target is narrow, but not empty (FD §6, §9.1): an outer structure that fixes one value through
     a lever that generic LR-PS lacks, without supersymmetry.
   - Three frictions in the screens are unstated:
     - FD axiom 2, read literally ("Gauge fields, Yukawas and kinetic terms are ordinary declared QFT"), conflicts with
       rigidity target T2. The one surviving candidate, an odd-level heterotic string, derives layer-one couplings.
     - The genericity screen never names its comparator. Read literally ("the same declared inputs") it makes every QFT
       outcome generic. In practice the comparator is the product (doublet) form.
     - R5's second clause is never applied: "if the count does not fall, what does it predict that generic PS does
       not?" (§4).

## 1. Method and verdicts

- Each obstruction was graded SOUND, SOUND-NARROWER-THAN-CITED, FLAWED, PREMISE or NOT CHECKED (BRIEF.txt). The
  auditors had the record and the brief, and no hypotheses from this session.
- Every place citing an obstruction was found by grep, and each closed item was checked against the obstruction's
  hypotheses. The referee then checked §0 and §6 item by item against the record.

| cluster | SOUND | SOUND-NARROWER-THAN-CITED | FLAWED | PREMISE | NOT CHECKED |
|---|---|---|---|---|---|
| UV and strings (§2) | strict K2's consequences; TAF; K2N's grades; HLC's theorem within its premises | J2 | — | — | type 0′'s runaway (literature grade, as recorded) |
| vacuum side (§3) | V1 Schur/notree/doublet; V3 f₀ lock, KS-G4, shapes; V6 H18; V7 NG-V2–V4; NC N3, N6 | V2 (through N4); V4 partner-slope citations; V8 W_B/NG-V5†; V9 Trap 2 and blindness claims; V10 depth; NC N2 (wording), N7 | V5, the "all orders" wording | Trap 2 as a screen (SPEC R2) | — |
| gauge side and screens (§4) | NG-G1 and H3; NG-G2; NG-G3; H9N; NG-G4; NG-G5†/G6† | soldering; candidate-framework closures as summarised; FD axioms and SPS-0 | H7's stated reason only | H8 scalars (item 5(c)); the screens | — |

## 2. UV and strings: J2 is one point on a line

**Where J2 comes from.**
- SPEC l.220–225 and K2N l.62–63 state J2. Test LR derives m_R = 4.518 × 10¹³ GeV with the PS phase starting at m_R
  (`RESULTS_2026-09-24_adjoint_parity_tests.md` l.427–433, l.768–770): "With b_L = b_R, g_L = g_R holds exactly
  throughout the PS phase". That is one-step matching: SU(4) and SU(2)_R × U(1)_{B−L} break at the same scale.
- J2 is applied as a killer in several places:
  - SPEC l.136 (with strict K2 and a stable vacuum, "no known string class");
  - PA l.33–39, the table row l.64, rows 2, 3, 7 and 8, and l.117–119;
  - NC l.32 and l.163, which say only the odd-level heterotic (5;5,5) qualifies.

**The data line** [C: `U_work/two_step_line_2loop.py`].
- The script runs the record's two-loop engine on strict K2's minimal G_3221 content: bidoublet + Δ_L(1,3,1)₂ +
  Δ_R(1,1,3)₂, with b = (−7, −7/3, −7/3, 7). The engine is KKQ's, byte-identical from `MBAR` on; only the import
  preamble differs.
- It reproduces KKQ's lens point (m_R = 1.699 × 10⁶ at 1/a = 5.017 × 10¹⁷). The one-loop script reproduces Test S's
  G_3221 b-vector and the record's one-loop crossing to 2 %.

| m_R (GeV) | SU(4) breaking M_C (GeV) | 1/α₃ − 1/α_L at M_C | note |
|---|---|---|---|
| 4.518 × 10¹³ | = m_R | −10 % | the one-step corner, J2 as worded (KKQ's control line; the referee's `corner_check.py`) |
| 10¹² | 3.6 × 10¹⁴ | −4.6 % | |
| 3.2 × 10¹⁰ | 2.3 × 10¹⁵ | 0 | g₃ = g_{B−L} = g_L = g_R = 0.5385 meet at M_C |
| 10⁸ | 5.4 × 10¹⁶ | +6.9 % | |
| 1.7 × 10⁶ | 5.0 × 10¹⁷ | +11 % | KKQ's lens-quotient point; the type-I seesaw needs y_ν ≈ 5 × 10⁻⁵ |

**What follows.**
- **Two scales, one fixed.** K1 and the data fix one combination of the two scales, not both. Along the whole line the
  SM data and g_L = g_R are kept.
  - Test LR's FIT label also asks for a cutoff Λ above M_C where g₄ = g_L = g_R. With the strict-K2 PS content above
    M_C, such a point exists only on the upper segment, m_R ≳ 10¹⁰ GeV (1.3 × 10¹⁰ at one loop; the three-coupling point
    is 3.2 × 10¹⁰ at two loops).
  - So PA l.117–119, "Relaxing J2 means giving up LR parity at low scales (K1) or the fit", is wrong in its logic. The
    segment from about 10¹⁰ up to 4.5 × 10¹³ GeV keeps both.
  - *12 Nov (`../higgs_parity_scoping_2026-11-12/NOTE.md` §2 and §6, unrefereed; applied at the author's
    instruction): at one loop the three-coupling value of m_R does not depend on M_C or on the rest of the content,
    for every content with 3b_L − 2b_3 − b_{B−L} = 0 (the invariant of Test GAP5). It is the zero of
    5/α₁ − 9/α₂ + 4/α₃ in the Standard Model running: 1.39 × 10¹⁰ GeV with the inputs of the two-loop script and
    of Test GAP5 (`numbers/hpn_note_invariant_output.txt` there; the one-loop script above has 1.3 × 10¹⁰).*
    - *The content of the table has the property. So does the doublet content χ_L + χ_R with no bidoublet,
      b = (−7, −19/6, −19/6, 9/2), whose two-loop point is m_R = 3.4 × 10¹⁰ GeV, M_C = 3.0 × 10¹⁶ GeV. A bidoublet
      alone adds +1, so the doublet content with a bidoublet does not have it.*
    - *Within errors the same scale is where the Standard Model quartic vanishes: 3.2 × 10¹⁰ GeV at two loops
      (DIP B8), 4.5 × 10¹⁰ at three (Test HPN). The record had both numbers and no link between them. The link is
      Hall and Harigaya's Higgs Parity (JHEP 10 (2018) 130), for Higgs doublets that are parity partners. Test HPN
      reproduces it: M_t = 172.55–172.79 GeV predicted against 172.57 ± 0.29.*
    - *It is generic to left–right models with that Higgs sector. The sector needs fermions with c = +1, and the
      author decided on 12 Nov not to admit them (SPEC K2′): HP-CLOSED. For the content of the table nothing makes
      λ_SM(m_R) vanish, and the coincidence selects no point on the line.*
- **The record already had the line**, before J2 was worded:
  - KKQ (27 Sep), with exactly this content;
  - Test S's W_B route, which breaks SU(4) by holonomy above m_WR
    (`RESULTS_2026-09-30_testS_superselected_D5.md` l.313–328).
- **One step is the menu-minimal point.** In Sym²(16) only the (10,1,3)-type field has an SM singlet that breaks
  SU(4) → SU(3): the (6,1,1) has no colour singlet and the (15,2,2) no SM singlet. So one step is what "menu only, no
  topology" gives. W_B, or a declared (15,1,1), gives the rest of the line.
- **Strict K2 on the line** [A; it agrees with K2N's G2 proof, K2N l.161–170].
  - Rank reduction needs a Y = 0 component with T₃R = t ≠ 0 and B−L = −2t. Since c = exp(−6πit), this is admissible
    only if t is a nonzero integer.
  - Minimally that is isospin 1 with B−L = ∓2. Larger carriers, such as the (35,1,5) with T₃R = 2 and B−L = −4, also
    qualify (K2N l.166–168).
  - On the line, only the carrier's G_3221 component is needed at m_R, not the whole PS multiplet.
- **Strings.**
  - (a) SU(4) broken in 4D below M_s: the light (1,1,3)₂ sits in a PS multiplet, minimally the (10,1,3), which must be
    massless at M_s. HLC applies.
  - (b) SU(4) broken by a Wilson line at 1/R ≤ M_s: the (10,1,3) is still a massless state of the higher-dimensional
    theory, since the holonomy only selects zero modes. HLC applies, if its four-dimensional premise P1 is extended to
    the higher-dimensional vacuum [A].
  - (c) SU(4) broken by an orbifold twist at M_s, with the triplets in twisted sectors. This is outside HLC's premise P2
    ("the Pati–Salam currents are left-moving, at levels (k₄, kL, kR)"), and it is uncounted. Its cost:
    - a weight floor of 3/(2k₃) + 2/(kR + 2), assuming the B−L level equals k₃: 9/10 at (3;3,3), below 1, where the
      (10,1,3) has 73/70;
    - m_R ≈ 2 × 10⁶ to 10⁷ GeV for M_C ≈ 5 × 10¹⁷ to 2 × 10¹⁷;
    - the type-I seesaw needs a small Yukawa, y_ν ≈ 5 × 10⁻⁵ (or extra light states);
    - 1/α₃ − 1/α_L ≈ +10 % at M_C, so equal-level string unification needs ~10 % thresholds or unequal levels, as for
      every string route ("a known hard problem", K2N l.394–395);
    - the level-matching condition with the U(1)_{B−L} current in place of J₄² is not proved (§7).

    Narrow, costly and unbuilt.
    *3 Nov (`../gap5_twisted_g3221_2026-11-03/REPORT.txt`, refereed): counted. The U(1)_{B−L} form of the level-matching
    condition is derived there as (K), (Q) and (R) [A]; (R) is new, not in HLC. Under strict K2 the variant is
    GAP5-DEAD at tree-level matching. The cost line above (kt = k3) is superseded: at kt = k3 no reading has a
    window point at g_s ≤ 1.5.*
- **Also.** The record's m_R-dependent numbers (the leptogenesis passes, the Σm_ν floor, the M_WR windows) sit at or near
  the one-step corner. Test S's two-step W_B chain is near the corner, with μ_* ≈ 1.09 m_R. The one-step m_R also
  appears as a data target at BP l.147–148 (Tm), SPEC l.214–215 (J1), BP l.933–934 and GBM B7.1.
- **Correction (applied as a dated note in SPEC J2).** J2 should read: "an admissible SU(2)_R × U(1)_{B−L} → U(1)_Y
  breaking at m_R, by a carrier whose SM-singlet component has T₃R = t, a nonzero integer, and B−L = −2t (minimally
  isospin 1 and B−L = ∓2; K2N-G2), with LR parity above m_R, and SU(4) broken at some M_C ≥ m_R on the data line. The
  one-step chain M_C = m_R = 4.5 × 10¹³ GeV is the menu-minimal point. Along the line the SM data and g_L = g_R are
  kept; a g₄ = g_L = g_R point above M_C exists only for m_R ≳ 10¹⁰ GeV, and at the string-scale end
  1/α₃ − 1/α_L ≈ +10 % at M_C."

**The other UV items.**
- **No N = 1 supersymmetry: SOUND.** c is central in the semisimple G_PS, so an N = 1 supercharge has c = +1.
- **Supersymmetry with charged supercharges: SOUND, with the record's refereed answer.**
  - A c = −1 representation of G_PS needs odd SU(4) quadrality and odd 2j_L + 2j_R. The smallest are (4,2,1), (4,1,2)
    and their conjugates, of dimension 8. So strict K2 leaves only N = 8, which has no chiral matter (H8N l.464–467).
  - A 4 of SU(4) alone, or an SU(2) doublet, is not a G_PS representation at all: (−1, −1, −1) acts as −1 on it
    (RS `prop:spinps-fields`, l.1529–1533).
  - NC §2.4's N = 4 case (Q in the 4) is therefore inadmissible too. The verdict, CLOSED, stands.
  - The first draft of this note proposed the opposite edit (§0 item 2).
- **Asymptotic freedom (TAF): SOUND.** It also holds on the line: U(1)_{B−L} is never asymptotically free, and the
  restored PS phase has non-AF SU(2)s.
- **The K2N grades: SOUND.**
  - The CONDITIONAL rows (smooth Calabi–Yau, S̃) are closed by strict K2, since they carry only K2′, not by J2.
  - The warped SO(11) closure rests on K2 violations first.
- **Type 0′'s runaway: NOT CHECKED.** It is literature grade, as recorded.

## 3. The vacuum side (V report)

1. **NC N4 and §0.** See §0 item 4. RO's own reading is that at a U(8)-symmetric declared sector the bit is a matching
   datum: D5 in the mass-independent reading, E under a positive cutoff, with a tilt about the size of a declared one.
   With the full one-loop potential, D5 is global only on narrow islands below κ_ref (`vacuum_e2e_2026-10`, FAIL (b)).
   - Nothing reopens.
   - N4 should say that the orientation's loop sign is right in the mass-independent reading but reading-dependent and
     small, and that the Li sign is declared.
2. **The partner-slope corrections of 25 Oct were never propagated.**
   - Over-general "any added fermion trace" closures sat at BP l.680, l.685 and l.815, ASA l.92, CS5 l.75 and VBL
     `CLOSED.md` l.30.
   - Stale "unrefereed" labels sat at BP l.290, 656, 812, 880, 1006 and 1102 (l.290 and l.1006 also say "outside the
     repo"; the checks are now `scripts/psl_*.py` in PSL's folder); SPEC l.357; PA l.61; OPT l.91; CS5 l.76; VBL
     `CLOSED.md` l.31 and l.124; `working/A_target.txt` l.82; the closed register l.439; and `context/spectral_route.md`
     l.170.
   - START_HERE had no entry for the lemma.
   - The linear-arena repair (at least 42 tachyons) is proved for added sectors y_B(H − cP₆H) on the 16's own index
     space, i.e. extra (4̄,1,2)-type fermions. PA l.82 drops that qualifier.
   - The knock-on: with the lemma refereed, its part of NG-V1 is THEOREM grade, and door H14 is CLOSED (theorem) (§0
     item 3).
3. **The W_B results and strict K2.** See §0 item 5(a). The places that reported the W_B outcome without that caveat are
   BP §8 l.1072–1073, BP's H22† row (l.821), SPEC J3 l.240 and PA row 10.
   - PA row 10 also cites NAS §1, which says the opposite.
   - BP l.1073–1074's "sees V₊ or the 10 and is not an energy" is the phrasing DN withdrew after its referee (DN l.784;
     rephrased at DN l.535–542).
4. **The ¼/¾ identity (DN R1) is quoted beyond its content** [C: `V_work/v8_twist_identity.py`].
   - Among SU(4) irreducibles with |λ| ≤ 8 it holds only for 1, 4, 4̄, 15, 20, 20̄ and 20″. It fails for every other
     strict-K2 boson representation (6, 10, 20′, 35, 45, 50, 64, 84 and so on), including the (10,1,3). DN states its own
     scope correctly (DN l.443–447, l.473, l.753–754).
   - FD axiom 4 (l.66–67), NC N7 (l.55), VBL `CLOSED.md` l.25, CS5 l.79–80 and BP l.1061 state it as general.
   - W_B is also the maximal SU(4) twist on the 36, 56 and 84 (odd quadrality, so admissible as fermions). Over DN's 16
     sectors it is not the maximum for the (36,1,2) or the (56,1,2) (`V_work/v8_maxtwist_output.txt`). So no window is
     expected there, but none was tested.
     *2 Nov (OA gap sweep Part 1): it was tested, in the vacuum-bit loop (I3-02, I4-04; VBL ITER_03 l.41–48,
     l.159–178; ITER_04 l.153–260). One massless multiplet of a B-unique K-type (36, 36̄ or 84′, both SU(2)s at least
     3-dimensional) selects W_B alone, with a g_R pole near 2/R; doublet K-types such as the (36,1,2) do so only with
     SU(2)-charged scalar helpers and stay non-perturbative. Both are MODEL-BUILDING. The doublet lemma (ITER_03
     l.155–157) covers doublet K-types only. The 56 cannot lower I4-04's β (b₃ ≥ 188 > 128).*
   - The conclusion survives under strict K2 on a simpler argument [A]. With all-boson bulk content and standard-sign
     Casimir energies (twisting raises a boson tower's energy, NGE l.90), the untwisted sector A-I-I minimises the
     one-loop energy in any representation, and its arena contains D5.
5. **"To all orders"** (§0 item 1). The overstatement is repeated at OPT l.60, ASA l.87 and CS5 l.99, which mean P2's
   single-trace η. VBL `TARGET.md` l.74 means the U(8)-breaking sextet η, for which the statement is exact.
6. **Depth** (§0 item 4). The same arena problem appears at BP l.639 (heavy bosonic exchange "aligns the condensate, as
   an extension"): Test J's heavy field is the precursor X ≅ (4,1,2) (`RESULTS_2026-09-24_adjoint_parity_tests.md`
   l.82).
7. **Wording only, no change of status.**
   - BP l.297–298 states KS-G4 more broadly than its source, which restricts the shape −4 to "this composite"
     (`RESULTS_2026-09-22_krein_sector.md` l.108–114).
   - LR §2.4 l.173 and NC §3 l.177–178 round NAS Fact 1 up to closing all of H17's U(8)-invariant part. It closes η_eff,
     under its stated conditions (Dirac blocks off, constant fields, no PS gauge background; NAS l.57–63), not the Li
     sign.
   - NC N5 and COS §7 l.495 say thermal effects see only the norm. Thermal gauge masses do split the decuplet from the
     sextet, at order g²T² and with the colour-breaking sign (P2 l.70, l.296–299).
   - NC §2 row 2 grades all bulk self-interactions CLOSED. The current–current class sees the orbit with a declared
     sign, so it is MODEL-BUILDING (NC's own l.118–120).
   - NC N2 lists (6,1,1), (1,2,2) and the triplets as transitive on their unit spheres. That holds for the real forms
     only: SO(6) on the unit sphere of ℂ⁶ preserves |v·v|, and a complex bidoublet or triplet is not transitive either.
     The (4,1,1) and the SU(2) doublets are transitive as complex representations. The conclusion is unchanged.

## 4. The gauge side and the screens (G report)

1. **H8 scalars and the H8 majorant reduction.** See §0 items 3 and 5(c).
   - Citations that drop H8N's qualifier ("'CLOSED' here means that the towers supply no protection beyond what the
     separated reading already declares"): LR l.51; CS l.60; the superspace note l.52–55 and l.133.
   - The superspace note's l.135 already carries the split.
2. **Screens turned into closures.**
   - CS5 l.47 (screen C0) returns "FAIL covered: CLOSED-BY-RECORD" for any record coverage, MODEL-BUILDING and
     OPEN-GENERIC entries included. 11 of the loop's 39 ideas end there (`G_work/scripts/ledger_count.py`).
   - CS5 l.22 says "stop at the first FAIL", and C3 (the input count, l.108) runs before C5 (genericity), C8 (ghosts)
     and C9 (data). C3's PASS/FAIL (CS5 l.111) and BP's MODEL-BUILDING definition (BP l.787) use only R5's first
     clause; the second is asked but never decides.
   - So an idea that keeps the count but predicts something new is filed MODEL-BUILDING and never judged on its
     prediction. No instance is shown (no OPEN-SPECIFIC verdict exists anywhere), so this is a procedural gap.
   - Five loop ideas stopped at C3 alone: I1-10, I1-12, I2-03, I2-04 and I2-05. I2-04 also leaned on the
     partner-slope lemma's over-general form.
     *2 Nov (OA gap sweep Part 3): re-screened on R5's second clause; all five CLAUSE2-NONE, grades unchanged.*
   - Further round-ups:
     - FD l.54 says each axiom is "read off a record result". Axioms 2 and 3 rest on BP §4, which BP calls a pattern
       (BP l.961–963), and axiom 2 misquotes BP §3.1 ("every local, continuous, Lorentzian door is closed or model
       building"; BP §3.1 has local OPEN-GENERIC and UNTESTED doors).
     - LR l.45 says "All the record's closures trace to two theorems".
     - LR l.199 marks AS rigidity CLOSED.
     - START_HERE l.562–563 says "every concrete outer-theory route under strict K2 is closed or has a low prior". That
       omits the OPEN-GENERIC survivors.
     - The holography labels listed in §0 item 3.
   - LR l.192 ("the bundle's local geometry ... CLOSED") is right on the strict-K2 linear arena and is not regraded. BP's
     MODEL-BUILDING doors H13, H14′ and H16 add declared structure that is not the bundle's local geometry. *31 Oct: H14′ is now CLOSED (theorem), by the partner lock (`../untested_corners_2026-10-31/NOTE.md` §0 item 1).*
3. **H7's stated reason.**
   - BP l.497, BP l.856–857, PA l.85–86 and FD l.182 justify "low value" with "the observed graviton is massless and
     neutral". That observation does not bear on massive or higher-derivative PS-charged spin-2 multiplets.
   - The refereed grades are FD §8.4's (FD l.288–302): massive charged towers MODEL-BUILDING; σ's charged spin two is
     the H7 door itself, UNTESTED; higher-derivative and non-local UNTESTED; "H7 stays UNTESTED".
   - Supersymmetry leaves the graviton an R-singlet (BP l.496), and strict K2 leaves only N = 8 (H8N l.464–467).
   - NC l.177's "(model-building, FD §8)" reflects FD §8.4's grade for massive charged towers. NC lists H7 under its
     untested doors anyway, so this is imprecise rather than a mis-citation.
   - *3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice): H7 is now split and graded. Its record uses are CLOSED (theorem), given 𝒦 (Lemma G; Lemma F given H0b and H2). The two lemmas say where a PS charge of spin-two fields can sit: given H0b, or for gauge spin-two fields given 𝒦, on a species index, not on V. The multiplets' own grades come from Test FPS, FD §8.4, the creative round §3.10 and that note: σ's Fierz–Pauli branch CLOSED (tested, for constant classical vevs), towers MODEL-BUILDING, higher-derivative a ghost given H0a, non-local MODEL-BUILDING / CLOSED as a source of numbers; as a row, MODEL-BUILDING.*
4. **FD axiom 4 and the rigidity conclusion.**
   - "Not by minimising an energy, by DN (R1)" (FD l.67) is broader than R1 (§3 item 4). FD's own P3 (l.184) grants
     energetic windows with a bulk (6,1,1) or (10,1,3), MODEL-BUILDING.
   - FD §9.6's "no known non-SUSY source makes the bit an output" is literally true. LR l.199 rounds it to CLOSED; LR
     l.38–41 states it accurately.
5. **Cross-cutting.**
   - "CLOSED" carries five meanings in the record: theorem, data, tested, CLOSED-BY-RECORD and "as a source of
     numbers".
   - Naturalness is applied unevenly. The separated reading's tuned Higgs is the accepted answer, while the H8 towers and
     the soldering are closed on a tuning (§0 item 5(c)).
   - For SU(2)_R, LR parity is filed under "observation or consistency" (BP l.891). It is consistency with the premise 𝒦3
     (= SPEC K1), as BP l.884 already says.
   - A pattern drifts into axioms: BP §4 → FD axioms 2–3 → LR §3 → NC's "No candidate survives". Along the way BP's
     caveat "It may reflect what was computable" (BP l.962–963) is lost.
   - The constraint sector's half (II) is mixed: COS E1 was dropped under Trap 3; E4 and Henneaux–Teitelboim are
     compatible with no number; the literature mechanisms are generic by S4 (CS l.39–45, l.55–59, l.98). Its half (I) is
     door H9, CLOSED (theorem).

## 5. What reopens, and what does not

**Grades that change** (§0 item 3), none of them a new route:
- the H8 majorant → MODEL-BUILDING;
- H16's cone fermions → MODEL-BUILDING, conditional on (a);
- relaxation → untested; *2 Nov: already scoped as MODEL-BUILDING (EU I2; gap 3 below).*
- AS at full content → untested; *3 Nov: tested (Test SPS-F): SPS-F-DEAD with residue for the fixed-order branch;
  large-N_F untested.*
- constraint half (II) and holography → OPEN-GENERIC at best;
- H14 → CLOSED (theorem), the other way.

The H8 scalars wait on the author's call (c).

**Untested gaps found, each with a low prior and each cheap:**
1. W_B energetics with bulk fermions in the 36, 56 or 84: one LP. No window is expected, since other sectors twist the
   (36,1,2) and (56,1,2) more than W_B does.
   *2 Nov (OA gap sweep Part 1): covered by VBL I3-02 and I4-04, MODEL-BUILDING; the prior holds for doublet
   K-types alone; the 56 adds nothing.*
2. The depth ratio for a (1,1,3)-only exchange on the cone, if the cone is admissible (a). On the linear arena it fails
   earlier (§0 item 4).
   *2 Nov (Part 2): done. With LR parity the potential is unbounded along the light doublet wherever it is the
   lighter (every arena). On C2/C3 without the parity partner D5 is the tuned global minimum for 2b < c₃ < 4b, and
   with a declared double trace s only for s > 1/2 and c₃ < y(s). MODEL-BUILDING, conditional on (a).*
3. A relaxion-type scan of η: a declared sector, so at most MODEL-BUILDING. *2 Nov (Part 4): already scoped,
   MODEL-BUILDING, no test (EU I2, `../early_universe_selection_2026-10-31/REPORT.txt` l.41–59).*
4. Gauge–Yukawa asymptotic safety with the full (10,1,3) content, beyond SPS-0's toy.
   *3 Nov (`../safe_ps_full_2026-11-02/REPORT.txt`, refereed twice): tested, SPS-F-DEAD with residue for the
   fixed-order branch. Certified for B0 and B0 + V1–V5; no N_UV fixed point found for the rest of class K; three
   all-class mixtures UNDECIDED; large-N_F untested. No input moves.*
5. The twisted-sector G_3221 heterotic variant (§2, (c)): weights first; its data cost is known.
   *3 Nov (`../gap5_twisted_g3221_2026-11-03/REPORT.txt`, refereed): tested, GAP5-DEAD under strict K2 with the
   global form read as G_3221/<q, r>; condition (R) is the test's own [A] extension. Every tree-level match at
   g_s ≤ 1.5 needs a kt that (R) forbids. It reopens only without (R) (fractionally charged colour singlets required;
   kt ≠ k3; (8;7,7) with m_R 10⁴–10⁶ GeV), or at g_s ≥ 1.75 (≥ 1.57 with a factor 2.2 in the scale). At kt = k3,
   OA's form, nothing survives at the cap.*
6. Re-screening I1-10, I1-12, I2-03, I2-04 and I2-05 on R5's second clause. *2 Nov (Part 3): done; all CLAUSE2-NONE,
   grades unchanged.*

*2 Nov: gaps 1, 2, 3 and 6 are closed by the OA gap sweep (`../oa_gap_sweep_2026-11-02/REPORT.txt`, refereed; none
lowers the input count). Gap 4 is Test SPS-F (`../safe_ps_full_2026-11-02/`); gap 5 stays open.* *3 Nov: gap 5 is closed
too (GAP5-DEAD, `../gap5_twisted_g3221_2026-11-03/REPORT.txt`), so of the six only gap 4, Test SPS-F's, is left here.*
*3 Nov: gap 4 is done too (SPS-F-DEAD with residue, for the fixed-order branch only), so all six gaps are closed,
none lowering the input count.*

**Not reopened:** anything specific to the bundle that lowers the input count. Both auditors, the referee and this
session found none.

**For the next round** [I]: before NC is used as a screen, its N4, §0 l.27, the depth lines, §2.4's case list and N7
need the corrections of §6. N1, N3, N6 and N8 stand as written; N2 and N5 need only wording.

## 6. Record corrections

**Applied on 28 Oct**, as dated notes ("*28 Oct (obstruction audit …)*") and, where stated, status cells:
- **BP:**
  - l.300–302 ("to all orders");
  - l.297–298 (KS-G4 scope);
  - l.680, l.685 and the l.815 cell (H16, linear arena versus cone);
  - the lemma's stale labels at l.290, 656, 812, 880, 1006 and 1102;
  - H14 → CLOSED (theorem) at l.656 and the l.812 status cell;
  - the H8 majorant → MODEL-BUILDING at l.540 and the l.806 status cell;
  - the H8 scalar question as a dated note, status unchanged, at l.525, l.804's cell, l.863 and l.1101;
  - the counts after l.844 and in §0 item 3;
  - l.497 and l.857 (H7's reason);
  - l.639 (Test J's arena);
  - l.821's cell and after l.1074 (the W_B caveat, and DN's withdrawn phrase);
  - l.891 (SU(2)_R and 𝒦3);
  - l.147–148 and l.933–934 (one-step m_R).
- **SPEC:**
  - J2 (after l.225), with §2's text, and l.136 (variant (c) is uncounted);
  - J1 l.214–215 (one-step);
  - J3 l.240 (W_B caveat);
  - R1 l.350–353 (the H8 scalar question);
  - R2 l.357 (lemma refereed);
  - R5 (both clauses);
  - the genericity screen (comparator);
  - naturalness (the author's question (c)).
- **START_HERE:** l.562–563 (the OPEN-GENERIC survivors); l.567–571 (the H8 scalar question); a new entry for this audit,
  with the partner-slope lemma's refereed result.
- **PA:** l.61; l.82; row 10; l.117–119.
- **FD:** axioms 2–4 (after l.70); Seed A's reason (after l.122); P1's H7 reason (after l.186).
- **LR:** l.45; l.192 (no regrade; a cone caveat); l.199 (AS; and variant (c) beside the strings row).
- **VBL:**
  - CS5 l.47 (C0 should return the covering entry's own grade), l.76, l.81, l.102 (one loop; P2's single-trace η),
    l.111 (both clauses of R5) and l.229 (holography);
  - `SCREENS.md` (C0 and C3);
  - `CLOSED.md` l.25, l.31 and the l.124 cell;
  - `TARGET.md` l.74 (which η);
  - `working/A_target.txt` l.82;
  - the closed register l.323 (X133) and l.439 (O11).

**Not applied in this pass** (outside the list the author approved, or another session's file):
- **NC**, which is uncommitted and in another session's hands:
  - N4 and §0 l.27 (the orientation's sign, §0 item 4);
  - l.28–29 and l.59–64 (depth); *2 Nov: dated notes added (OA gap sweep Part 2).*
  - §2.4 and l.41–42 and l.76: only N = 8 survives, not "N = 4 or N = 8" (§2);
  - N2 (real forms); N5 (thermal); N7 (R1's scope);
  - §2 row 2 (MODEL-BUILDING);
  - l.77 and l.154–159 (relaxation); *2 Nov: dated notes added (OA gap sweep Part 4).*
  - l.177 (H7);
  - §3 (variant (c), with its full cost).
- **Others:** ASA l.87 and l.92; OPT l.60 and l.91; GBM l.87 (B5) and l.89 (B7.1, one-step m_R); CS l.31 and l.110
  (half (II) only); the superspace note l.52–55 and l.133; `context/spectral_route.md` l.170.

## 7. Not checked

- `lem:formfactor` beyond its kernel; the `rem:lockscope` scans; door H3 Prop. 1 steps 4–5; H8N's representation tables
  and fermion propositions; the soldering's scans; T₂,₄,₆'s su(8,8) image; HLS Part H; DN's LPs; HLC's weight tables.
- The depth ratio for non-uniform exchanges; an LP for exotic bulk fermions, including how the (84,1,2) behaves over the
  16 sectors; the two-loop sum-rule M_t on the two-step line (expected to stay high, by quasi-fixed-point focusing).
- Variant (c)'s level-matching condition with the U(1)_{B−L} current in place of J₄², asserted [A] and not proved; the
  string literature behind it.
  *3 Nov: derived as (K), (Q) and (R) in `../gap5_twisted_g3221_2026-11-03/PROTOCOL.txt` §2.1 [A], refereed;
  (R) is new.*
- Type 0′'s runaway (literature grade, as recorded). Other literature claims ([L]) in the reports are from memory.
- The magnitude side (NG-M1, NG-M2†) was read, not audited.
  - Its completions are one-step and mostly product-form.
  - The sum-rule overshoot is robust to the content: Test LD covers the (10,1,3).

## 8. Files

- `NOTE.md` (this file).
- `working/BRIEF.txt`: the shared brief.
- `working/U_work/`: `U_report.txt` (this session's notes); `two_step_line.py` (one loop) and
  `two_step_line_2loop.py` (the record's engine), each with its output.
- `working/V_work/`: `V_report.txt`; `v2_lock_check.py`, `v8_twist_identity.py` and `v8_maxtwist.py`, with their
  outputs.
- `working/G_work/`: `G_report.txt`; `scripts/g_checks.py` and `scripts/ledger_count.py`, with their outputs.
- `working/referee.txt` (the referee's report) and `working/referee_work/` (its re-run logs and `corner_check.py`).
- The two-loop scripts need a Python with scipy (the WindowsApps 3.11 install has it). The others run on the Codex 3.12
  runtime.

## 9. Referee and dispositions

One independent referee read the first version of this note against the record on 28 Oct (`working/referee.txt`). Every
finding was checked at source before it was applied. All were accepted.

| # | finding | disposition |
|---|---|---|
| M1 | The charged-supercharge fix was wrong: (1,2,1) and (1,1,2) are not G_PS representations; strict K2 leaves only N = 8 (H8N l.464–467), and NC's own N = 4 case fails too. | Accepted. §2 rewritten; NC's correction reversed in §6; §0 item 2 records the error. |
| M2 | J2's carrier "isospin ≥ 1, B−L = ∓2" was narrower than K2N-G2 (B−L = −2T₃R; the (35,1,5)). | Accepted. §2's text and the SPEC J2 note use the general form. |
| M3 | The H8 grades appear at BP l.85–89, 520–525, 540, 839–844, 862–863, 1084–1086 and 1099–1101, not only l.804 and l.806. | Accepted. Every place got a dated note (§6). |
| S1 | H16's cone regrade must carry the cone condition. | Accepted (§0 item 3), with PSL's full wording. |
| S2 | More stale labels (BP l.290, l.1006's second clause, OPT l.91, CS5 l.76, A_target l.82), and the H14 knock-on. | Accepted. H14 → CLOSED (theorem), by the H9 precedent; counts revised. |
| S3–S6 | J2's scope: the FIT-type Λ exists only for m_R ≳ 10¹⁰ GeV; variant (c)'s cost omitted the ~10 % mismatch; m_R-dependent numbers are "at or near" the corner, not all one-step; the one-step m_R also stands at BP l.147–148, SPEC J1, BP l.933–934 and GBM B7.1. | Accepted (§2, §6). |
| S7 | `TARGET.md` l.74's η is the U(8)-breaking sextet coefficient; for it the statement is exact. | Accepted. That line now names which η, and is not weakened (§0 item 1, §3 item 5). |
| S8 | W_B is the maximal SU(4) twist on the 36, 56, 84, but over the 16 sectors not for (36,1,2) or (56,1,2). | Accepted (§3 item 4, §5). |
| S9 | The orientation's right sign holds only in the mass-independent reading; NC §0 l.27 is overstated, not wrong. | Accepted (§0 item 4). |
| S10 | The record's "yes" on the cone is TCS Prop. S3 and RS l.1556–1557; DN's [I] covers only the carry-over. | Accepted (§0 item 5(a)). |
| S11 | Depth for a (1,1,3)-only exchange: on the linear arena it fails before depth arises; live only on the cone. | Accepted (§0 item 4, §5). |
| S12 | The holography labels (GBM l.87, register X133, CS5 l.229) were missing from §6. | Accepted. The register and CS5 were corrected; GBM is listed as not applied. |
| S13 | The H8 scalar regrade is not "by mistake": BP l.860–861 set the closing criterion in advance; dropping it is the author's call. | Accepted. Moved to the premise questions (§0 item 5(c)); status unchanged; the targets sentence added. |
| S14 | LR l.192 should not be regraded. | Accepted (§4 item 2). |
| S15 | Point H7's reason at FD §8.4; supersymmetry leaves the graviton an R-singlet; strict K2 leaves N = 8. | Accepted (§4 item 3). |
| S16 | N2's "real" applies to the (6,1,1) too; the (4,1,1) and the doublets are transitive as complex representations. | Accepted (§3 item 7). |
| S17 | Type 0′ was graded SOUND but not re-derived. | Accepted: NOT CHECKED (§1, §2, §7). |
| m1–m20 | Citation lines (P2 l.355–358; BT l.58–59; FD l.66–67; NC l.54 is N6 itself; the superspace lines), the corner row's source, "verbatim" scope, variant (b) as [A], LR l.38–41 accurate, the "proof-level" over-reading, "at some M_C ≥ m_R", N7's listing, NAS Fact 1's conditions, the half-(II) split, and the soldering's tension with K1. | Accepted, all twenty, in place. |
