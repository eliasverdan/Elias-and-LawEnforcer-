# A creative pass on the vacuum sign (9 November 2026)

*Written in a fork of the main session, after the cone and K2 synthesis (`../cone_k2_scoping_2026-11-09/SYNTHESIS.md`).
The author asked to "keep thinking and creating the new framework we need for dynamics". I generated candidate
principles and checked each against the record before writing it down, as the standing rule requires.

Tags: [R] the record; [A] argued here; [L] literature. Nothing was computed here; the referee's checks are cited as
such. Every [A] claim is an argument, not a check. Not committed. *14 Nov (record update): committed since, in ffc152a (11 Nov).*

**Refereed 9 Nov** (`../outside_search_2026-11-09/working/referee_cp_os.txt`, items 1–14): 1 MUST-FIX, 5 SHOULD-FIX,
8 MINOR, all accepted and applied (§5). The verdicts stand; the job description was corrected.

Aliases: AS audit = `anti_selection_audit_2026-10-31/REPORT.txt`, with its corrections in `DISPOSITIONS.txt`, which
take precedence; RS = `restatement_paper/restatement.tex` (repo root); BP = `dynamics_blueprint_2026-10/NOTE.md`;
BT = `bidoublet_tilt_2026-10/NOTE.md`; W1 = `gauge_loop_so77_2026-11-05/REPORT.md`; GL-NR = `gl_mechanisms_2026-11-06/
NOTE.md` §7.6; RO = `rankone_orientation_2026-10/NOTE.md`; NAS = `nonadditive_spectral_2026-10/NOTE.md`;
FS = `boson_channel_tests_2026-10-31/frontier_survey/REPORT.txt`; CCvS = Chamseddine–Connes–van Suijlekom.*

## 0. In brief

- Eight candidate principles looked new. All eight are in the record, or reduce to something that is (§1).
- They fail for one reason, which the 31 Oct anti-selection audit proves for a large class (its Theorem T) [R]:
  - Every convex function of the condensate's moment map (its colour and weak marginals) is largest at D5 at fixed
    norm. Measures outside that class need not be: minimal uncertainty and stabiliser size favour the sextet (AS items
    3, 7b, 8).
  - Fermion-induced energies are positive convex functionals of the spectrum. Minimising them pushes away from D5
    (Pauli democracy, `thm:lock`).
  - In every right-signed case the record found, the D5 preference is boson-signed: a term concave in a quantity that
    D5 maximises (AS audit §4 as corrected by its DISPOSITIONS.txt, M1).
    - Bosons coupled to first-moment data (a colour or weak marginal, or the u(8) part of G) give both halves of (i).
    - The vectors' second-moment quartic, −tr M_V⁴ log, gives the Li half (P1 l.141), while tr M_V² leans to E.
    - The sign is principled; which boson, which channel and how strong are not.
- So a new framework has a two-line job description (§2). It needs one of two things:
  - a reason to maximise over the internal state while minimising over the gauge fields;
  - a boson sector whose loops are concave in a quantity D5 maximises, stronger than the fermion trace, that is present
    for a job of its own.
- The record lists little as untested that fits this description (§3).

## 1. The eight candidates and where the record has them

| # | candidate | what it would do | where the record has it | status |
|---|---|---|---|---|
| 1 | Maximum entropy of the fermion state. This covers CCvS's spectral action read as an entropy, and Jacobson-type entanglement equilibrium. | The entropy at fixed norm is largest at rank one, so κ comes out right. | `missing_ingredients_2026-09-22/ADDENDUM_2026-09-23_other_side.md` l.87; `dynamics_diagnosis_2026-09-25/DIAGNOSIS.md` l.119-120; AS audit item 6; `dynamics_last_round_2026-10-27/NOTE.md` l.183; g² = 7.1 at `missing_ingredients_2026-09-22/SYNTHESIS.md` l.172; reasons (i)–(iv) at `missing_ingredients_2026-09-22/working/O_otherside.md` l.339-345 | Nothing derives the split between maximum entropy and least action. Applied to the gauge fields, it flips their sign. The CCvS entropy used as an action gives g² = 7.1. Jacobson-type derivations are OPEN-GENERIC and silent on the quartic sign. |
| 2 | The vacuum as an unentangled ("pure") condensate. | κ = purity of ρ = HH†/tr; η = colour–weak separability. | `missing_ingredients_2026-09-22/ADDENDUM_2026-09-23b_D5.md` l.13 ("not new"); `.../working/E_equivalences.md` l.77; Test U (`dynamics_options_2026-10-13/working/A_spectral_action.txt` l.66) | A restatement of (i): REFORMULATION. |
| 3 | The most classical (coherent) state, with einselection by the gauge environment. | PS coherent states are D5's orbit. | `classicality_screen_2026-10-30/NOTE.md`; AS audit items 7a–7c | Characterises D5 but does not select it. Across components, minimal uncertainty picks the sextet. |
| 4 | Competitive exclusion, as in a single-mode laser. | One mode takes the whole condensate. | [A; checked by the referee] In Lamb's two-mode theory a single mode wins when cross-saturation exceeds self-saturation. In the condensate's language that is ½(β − θ) Σ\|s_k\|⁴ + ½θ(Σ\|s_k\|²)² with θ > β: a negative single trace plus a positive double trace. That is Li's regime (RS prop:shapes, l.1900–1935; AS audit E3), at the U(8) level: it gives κ, not η. | Declared. |
| 5 | The He-3 A phase, Stoner ferromagnetism and spin-1 ferromagnetic condensates. | A bosonic mediator stabilises the product state. | `brainstorm_dynamics_2026-09-28/BRAINSTORM.md` l.155-163 (Ho; Ohmi–Machida; "Stoner's lesson"); AS audit §4, E1–E6 | The sign is principled; the mediator is declared. The record's magnitudes fail. |
| 6 | Natural geometric extremals. D5 is the pure-spinor square, a decomposable self-dual 5-form. Also Hitchin's volume on stable forms. | D5 is where the form is "simplest". | [A; referee r1, r2] Maximal comass at fixed norm is another statement of (i): comass ≤ norm, with equality exactly for decomposable forms, and on the unit sphere of Sym²(C⁸) only D5's orbit attains it. The comass is convex in H but not a function of the moment map, so it lies outside Theorem T's class; T's reading still applies. Hitchin's volume does not exist here: no 5-form in ten dimensions is stable (252 > 100), and Hitchin volumes vanish on decomposable forms. | Characterises D5 but does not select it. These principles maximise, and energies do not. |
| 7 | A large boson multiplet doing double duty: the (15,2,2) amplifying the bidoublet's tilt, or the parity partner Δ_L. | More bosons coupled to the marginals. | BT §0, Variants: "a declared (15,2,2) cancels the log", because the full Dirac menu is U(8)-invariant; with a factor of 2 in mass the tilt is 6–400 times smaller. Δ_L is already in W1's content (W1 l.190), so its effect is inside W1's verdict. | Refuted: the (15,2,2) cancels or shrinks the tilt rather than amplifying it. |
| 8 | Maximal isotropy under the fibre's own SO(6,4). D5's stabiliser is the largest there. | Michel's principle with the larger group picks D5. | `oa_gap_sweep_2026-11-02/REPORT.txt` l.190 (I2-03); seam O17. On the dynamical side: "every bounded SO(6,4)-invariant quartic on the 126 is λ Q2² (shape-blind), and D5 is a saddle of F/Q2² for every quartic that sees orbits" (`oa_gap_sweep_2026-11-02/working/gap6_screen.txt` l.55-56) | REFORMULATION, CLAUSE2-NONE. The full non-compact analysis, O17, has not been run. |

Also checked: the (15,2,2) lies in the negative-norm part of Λ⁵ of the (6,4) fibre. The record's Krein analysis
already found its sign anti-correlated with the sextet's, so the two are not one datum
(`missing_ingredients_2026-09-22/working/K_krein_graph.md` l.90, l.375).

## 2. The job description [A, from R]

- The bit is the sign of (concave bosonic curvature in a quantity D5 maximises, first- or second-moment) minus (convex
  fermionic curvature), at fixed norm (AS audit §4, last paragraph, as corrected by its DISPOSITIONS.txt, M1).
- Nature has ordered states that are "pure" or "product": the He-3 A phase, ferromagnetic spin-1 condensates,
  single-mode lasers. Each gets its sign from an interaction channel outside the order parameter: spin fluctuations in
  He-3 A, the spin-dependent scattering length in spin-1 condensates, the shared gain medium in a laser. That strength
  is a property of the material, not a consequence of the fermions. This is the record's "Stoner's lesson", seen from
  outside.
- So a framework lowers the count only if it does one of two things.
  - **(a) Maximise over the internal state, minimise over the gauge and metric fields, with a reason for the split.**
    - The natural reading: the Majorana condensate is a property of the fermion state (its pairing correlations), and
      the gauge fields are background fields.
    - Nothing in the record derives this split.
    - A thermal version supplies no vacuum sign.
      - At high T the quartic is the running quartic at μ ~ πT, up to O(g⁴) matching terms.
      - Two thermal terms do depend on the shape: the T² masses, colour-breaking on the linear arena and blind inside
        the decuplet (crux rem:sign:thermal); and the vectors' cubic, −(T/12π)Σ m_V³, which leans to D5 (referee r1).
      - Both vanish as T → 0, so they act on the history (X83), not on the vacuum.
    - Proper thermodynamics does not help either. The order parameter minimises the full free energy, Dirac sea
      included, which is on the lock side at every norm the record computed (O_otherside.md O-F8, l.302–345). Only the
      normal-ordered free energy has the SM at its minimum, and it flips the gauge sign.
  - **(b) Supply a boson sector concave in a quantity D5 maximises, stronger than the fermion trace, and present for a
    reason of its own.** The quantity can be a first-moment one (a coupling to the colour and weak marginals) or a
    second-moment one, such as the vector mass matrix.
    - The record's forced bosons with fixed couplings to the condensate are the gauge fields and, in the spectral
      reading, the bidoublet.
    - The bidoublet's D5 sign does not depend on the regulator (crux Prop. sign:bidoublet), but it is 1–7 % of b and
      needs a declared mass.
    - The gauge fields give the right sign through the running from a shape-blind start (W1), but fail on the numbers:
      the light doublet (crux l.2754–2756) and the neutrino fits (GL-NR).

## 3. What the record still lists as untested, measured against this description

- **O17**: the non-compact Spin(6,4) Michel analysis on the full 16 (`untested_corners_2026-10-31/working/survey_2026-10-30.txt`
  l.184, l.658). It can only characterise D5 (item 8).
- **Min–max principles and Sitarz's fermionic action**, from the 30 Oct reformulation survey,
  `untested_corners_2026-10-31/working/survey_2026-10-30.txt` (C17, l.531–545; Sitarz, l.380). A min–max principle is
  the natural home of (a). By §2 it would need its own reason for the split.
- **The large-N_F branch of PS-level gauge–Yukawa asymptotic safety.**
  - The fixed-order branch with the full (10,1,3) was run on 2–3 Nov: SPS-F-DEAD with residue
    (`safe_ps_full_2026-11-02/REPORT.txt` §0; BP l.1349).
  - Safe PS as published fails strict K2 five times, and leading-order large-N_F fixed points may not be robust
    (FD §9.5).
  - It would be a type (b) rigidity.
- **Door 0 and H10**: an outside dynamics. Its target is (b).
- **Followed up the same day:**
  - min–max principles and Sitarz (`../minmax_scoping_2026-11-09/NOTE.md`);
  - the outside search (`../outside_search_2026-11-09/NOTE.md`);
  - H10 (`../h10_scoping_2026-11-09/NOTE.md`).

## 4. Sources

- AS audit: §0 (Theorem T), §1 (table, items 1–12), §4 (exceptions E1–E6 and the closing reading of the bit);
  `anti_selection_audit_2026-10-31/DISPOSITIONS.txt` (the corrections, which take precedence; M1 corrects the
  exceptions lemma).
- `missing_ingredients_2026-09-22/working/P1_ncg.md` l.139-146 (the vector quadratic and quartic terms).
- crux = `crux_paper/crux.tex` (repo root): Prop. sign:bidoublet; rem:sign:thermal; l.2754–2756.
- The other files are cited inline in §1 and §3.

## 5. Referee dispositions (9 Nov)

All 14 items of `../outside_search_2026-11-09/working/referee_cp_os.txt` (items 1–14) were accepted and applied. The
main-session checks were done against the cited files.
- **[1] MUST-FIX, the job description.** It rested on the AS audit's "exceptions lemma", which the audit's
  DISPOSITIONS.txt retracts (l.6–15): −tr N², a second-moment quantity, also puts D5 at the minimum. Confirmed in
  DISPOSITIONS.txt and P1 l.141. Applied in §0 and §2.
- **SHOULD-FIX items.**
  - [2] row 6: comass outside T's class; Hitchin inapplicable.
  - [3] §0: the scope of "every natural measure".
  - [4] the thermal remark.
  - [5] the bidoublet as a second forced boson; the light doublet as the gauge route's main obstruction.
  - [6] SPS-F was tested on 2–3 Nov, so only the large-N_F branch is untested.
- **MINOR items.**
  - [7] the g² = 7.1 citation.
  - [8] RS prop:shapes's lines; κ only.
  - [9] O-F8.
  - [10] the 30 Oct survey is in the repo.
  - [11] the analogues' sign sources.
  - [12] aliases.
  - [13] gap6_screen.
  - [14] row 7 refuted rather than closed.
