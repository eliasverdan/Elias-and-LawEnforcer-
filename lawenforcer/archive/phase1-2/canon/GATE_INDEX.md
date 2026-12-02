# Gate index

*Generated 2026-08-31 by `scripts/tools/build_gate_index.py`. Do not hand-edit - regenerate.*

**617 documents** - 529 gate records, 88 ledgers/notes

## Status roll-up

| status | count |
|---|---|
| RETRACTED | 6 |
| VOID | 1 |
| STALE | 23 |
| SUPERSEDED | 2 |
| unmarked | 497 |

`unmarked` means the document carries no explicit status banner. It is
**not** a claim that the document is live - it is the gap this index
exists to make visible.

## The banner convention

A status is recognised **only** from a deliberate banner in the first 12 lines:
a heading or blockquote line whose first word is a status word. Prose that
merely *mentions* a retraction does not count.

New gate documents should open with one of:

```markdown
> # RETRACTED 2026-08-10
> # VOID - superseded by gate NNN
> # STALE - SUPERSEDED by gates NNN/NNN
> # PARTLY STALE - section N superseded
```

followed by a short paragraph saying what is withdrawn, what survives, and
where the successor is. Live documents need no banner.

## Gates, newest first

| gate | status | exit | title | file |
|---|---|---|---|---|
| 761 |  | X / 761-NOT-EVALUABLE | Gate 761: matched-EFT open-region feasibility and evaluability (v9 | `MATCHED_EFT_OPEN_REGION_AND_EVALUABILITY_GATE_v94.md` |
| 760 |  | O / 760-NO-FORCED-CLOCK-OR-SCALE-MAP | Gate 760: forced transmutation and Hosotani computation licence (v | `FORCED_TRANSMUTATION_AND_HOSOTANI_GATE_v94.md` |
| 759 |  | R / 759-MAJORANA-DOMAIN-NOT-FORCED | Gate 759: fermion domain and compensated-triality closure (v94) | `FERMION_DOMAIN_AND_COMPENSATED_TRIALITY_GATE_v94.md` |
| 758 |  | R / 758-TWO-DOMAIN-NOSCALE | Gate 758: minimal two-domain boundary dynamics and no-scale obstru | `TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md` |
| 757 |  | O / 757-AUXILIARY-BPS-CAP | Gate 757: fluxed-cycle physical-carrier hard stop (v94) | `FLUXED_CYCLE_PHYSICAL_CARRIER_GATE_v94.md` |
| 756 |  | O / 756-GEOMETRIC-TRILEMMA | Gate 756: unified geometric completion and anomaly-cascade audit ( | `UNIFIED_GEOMETRIC_COMPLETION_GATE_v94.md` |
| 755 |  | O / 755-DOMAIN | Gate 755: boundary RG ideals and equivariant quotient-eta audit (v | `BOUNDARY_RG_AND_EQUIVARIANT_ETA_GATE_v94.md` |
| 754 |  | O / 754-NOSTABILIZED-L | Gate 754: strict-defect gap, high-scale saturation and interval-le | `STRICT_DEFECT_GAP_AND_LENGTH_GATE_v94.md` |
| 753 |  | O / 753-SIGNFREE | Gate 753: localized `Delta` activation without a fitted mass (v94) | `LOCALIZED_DELTA_ACTIVATION_GATE_v94.md` |
| 752 |  | O / 752-DOMAIN-NODERIVE | Gate 752: physical self-adjoint defect/factorized-domain derivatio | `PHYSICAL_SELF_ADJOINT_DOMAIN_GATE_v94.md` |
| 751 |  | F / 751-NODERIVE | Gate 751: UV-defect activation, Higgs firewall and fixed-point inf | `UV_DEFECT_ACTIVATION_HIGGS_INFLOW_GATE_v94.md` |
| 750 |  | G / 750-SPURION | Gate 750: shared orbifold Higgs/Segre projector and bulk-spurion o | `SHARED_ORBIFOLD_HIGGS_SEGRE_PROJECTOR_GATE_v94.md` |
| 749 |  | R | Gate 749: minimal SO(6,5) orbifold Higgs firewall and spectral ran | `MINIMAL_SO65_ORBIFOLD_HIGGS_FIREWALL_GATE_v94.md` |
| 748 |  | C | Gate 748: spectral Majorana fork and faithful triality closure (v9 | `SPECTRAL_MAJORANA_FORK_AND_TRIALITY_CLOSURE_GATE_v94.md` |
| 747 |  | P | Gate 747: spectral particle grading and Higgs-birth obstruction (v | `SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE_v94.md` |
| 746 |  | C | Gate 746: structural Higgs insulation and baryon triality (v94) | `HIGGS_INSULATION_AND_BARYON_TRIALITY_GATE_v94.md` |
| 745 |  | R | Gate 745: no-fit scalar naturalness, proton and coefficient-budget | `NO_FIT_SCALAR_NATURALNESS_AND_PROTON_GATE_v94.md` |
| 744 |  | O -- THE MAJORANA ROUTE CLOSES STRUCTURALLY, BUT THE FULL PHASE RG | Scalar/Majorana phase RG and matching gate (v94) | `SCALAR_MAJORANA_PHASE_RG_MATCHING_GATE_v94.md` |
| 743 |  | C | Scalar-completion vacuum and spectrum gate (v94) | `SCALAR_COMPLETION_VACUUM_SPECTRUM_GATE_v94.md` |
| 742 |  | S — DECLARED MODEL FREEZE | Deck-preserving scalar/Majorana completion model-freeze gate (v94) | `DECK_PRESERVING_SCALAR_MAJORANA_COMPLETION_GATE_v94.md` |
| 741 |  | S -- EXACT SYMMETRY-BLOCK CLOSURE; NUMERICAL RG OBSTRUCTED | Independent allowed-coefficient RG gate (v94) | `INDEPENDENT_ALLOWED_COEFFICIENT_RG_GATE_v94.md` |
| 740 |  | O — INPUT-SUFFICIENCY OBSTRUCTION | Scalar/Higgs/spurion provenance and operator-sufficiency gate (v94 | `SCALAR_HIGGS_SPURION_LEDGER_GATE_v94.md` |
| 738 |  | I -- INCONCLUSIVE: no framed branch meets the registered closing | Gate 738: corrected scale-honest charged-mode continuation (v94) | `SCALE_HONEST_FRAMED_WALL_CONTINUATION_GATE_v94.md` |
| 737 |  | C -- THE FINITE ALGEBRAIC PILOT CLOSES, BUT THE CURVED CONTINUUM A | Gate 737: causal-cylinder smoothened BV/BFV pilot on the marked \( | `CAUSAL_CYLINDER_SMOOTHENED_BV_BFV_PILOT_GATE_v94.md` |
| 736 |  | D -- DEMOTION, WITH PROTECTED ZEROS | Gate 736: deck-Z3-resolved local BRST cohomology and counterterm s | `DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md` |
| 735 |  | N -- THEOREMS SURVIVE, PHENOMENOLOGY WORSENS: THE ARC IS RE-RUN AT | CORRECTED CONSTANT RE-RUN GATE (v94) | `CORRECTED_CONSTANT_RERUN_GATE_v94.md` |
| 734 |  | X -- ONE CONSTANT MIS-SOURCED: THE AUDIT TRACES EVERY COMMITTED CO | COMMITTED CONSTANTS AUDIT GATE (v94) | `COMMITTED_CONSTANTS_AUDIT_GATE_v94.md` |
| 733 |  | C -- ROUTE CLOSED: THE FRACTIONAL INSTANTON ACTION IS DERIVED, NOT | FRACTIONAL INSTANTON ACTION GATE (v94) | `FRACTIONAL_INSTANTON_ACTION_GATE_v94.md` |
| 732 |  |  | Metric-bundle programme — consolidation pass | `PROGRAMME_CONSOLIDATION_2026-08-26.md` |
| 732 |  | R -- READING ADJUDICATED, SOURCE MISSING: THE MONOLITH ALREADY ASS | Z3 READING ADJUDICATION GATE (v94) | `Z3_READING_ADJUDICATION_GATE_v94.md` |
| 731 |  | T -- TOWER EXACT, READING FORCED: THE GAUGE TOWER ON THE COVER IS  | GAUGE TOWER EIGENVALUE GATE (v94) | `GAUGE_TOWER_EIGENVALUE_GATE_v94.md` |
| 730 |  | G -- GEOMETRY DERIVED, WINDOW SQUEEZED: THE DECK-MODE SPECTRUM IS  | DECK MODE SPECTRUM GATE (v94) | `DECK_MODE_SPECTRUM_GATE_v94.md` |
| 729 |  | V -- COEFFICIENTS DERIVED, CHAIN VIABLE: THE RADIATIVE Z3-BREAKING | RADIATIVE DIRAC IMAGE COEFFICIENT GATE (v94) | `RADIATIVE_DIRAC_IMAGE_COEFFICIENT_GATE_v94.md` |
| 728 |  | S -- SILENT BUT STRUCTURED: THE LIGHT SECTOR IS SILENT ON THE DIRA | LIGHT-SECTOR DISCRIMINANT GATE (v94) | `LIGHT_SECTOR_DISCRIMINANT_GATE_v94.md` |
| 727 |  | D -- DIRAC DOMINANCE DERIVED: THE COMMITTED Z3-BREAKING ORIGINS (R | Gate 727: programme bath application IV -- the committed origins o | `DECK_Z3_BREAKING_ORIGIN_GATE_v94.md` |
| 726 |  | F -- TWO ROUTES WITH DERIVED FLOORS: OVER THE SURVIVING COMMITTED  | Gate 726: programme bath application III -- the resonant window an | `RESONANT_WINDOW_REHEATING_FLOOR_GATE_v94.md` |
| 725 |  | Q -- SQUEEZED: THE COMMITTED HIERARCHICAL M_EE CHANNEL MISSES THE  | Gate 725: programme bath application II -- eta_B through the commi | `ETA_B_TEXTURE_PROPAGATION_GATE_v94.md` |
| 724 |  | H -- BRIDGE ESTABLISHED: THE PROGRAMME'S ELECTROWEAK SECTOR CONVER | Gate 724: programme bath application I -- the sphaleron--baryon br | `SPHALERON_BARYON_BRIDGE_GATE_v94.md` |
| 723 |  | T -- MIXED CONES EXACT: EVERY FLAT-LIMIT MIXED-TOWER BRANCH PROFIL | Gate 723: programme-derived compact bath XI -- the exact rational  | `EXACT_MIXED_CONE_ZEROS_GATE_v94.md` |
| 722 |  | G -- GAUSSIAN BATH SYNTHESIZED: ONE DRUDE KERNEL, FULLY SPECIFIED  | Gate 722: programme-derived compact bath X -- the Gaussian influen | `GAUSSIAN_BATH_SYNTHESIS_GATE_v94.md` |
| 721 |  | B -- NLL BAND STRUCTURED: THE FIXED POINT EXISTS AND IS UNIQUE FOR | Gate 721: programme-derived compact bath IX -- the NLL band of the | `NLL_BAND_STRUCTURE_GATE_v94.md` |
| 720 |  | Z -- DECK-EXACTNESS ESTABLISHED: THE LOOP FACTORIZES INTO A LEFT C | Gate 720: programme-derived compact bath VIII -- deck-exactness of | `DECK_EXACT_LOOP_GATE_v94.md` |
| 719 |  | Y -- MIXED PROFILES DERIVED: EVERY TRANSVERSE BRANCH IS A PURE SHI | Gate 719: programme-derived compact bath VII -- the mixed sigma=0/ | `MIXED_TOWER_VERTEX_PROFILE_GATE_v94.md` |
| 718 |  | V -- VERTEX PROFILE DERIVED ON THE SIGMA=+-2 TOWERS: THE EXACT CG  | Gate 718: programme-derived compact bath VI -- the exact vertex pr | `EXACT_COMPACT_VERTEX_PROFILE_GATE_v94.md` |
| 717 |  | W -- RATE REASSEMBLED ON THE DERIVED BATH: GAMMA SCALES EXACTLY AS | Gate 717: derived-bath rate reassembly and the row-23 supersession | `DERIVED_BATH_RATE_REASSEMBLY_GATE_v94.md` |
| 716 |  | M -- SMEARED-TOWER LANDAU MATCHING LAYER DERIVED: THE SUPPORT FAN  | Gate 716: programme-derived compact bath V -- the smeared-tower La | `SMEARED_TOWER_LANDAU_MATCHING_GATE_v94.md` |
| 715 |  | A -- CURVATURES DERIVED AND PLASMA TOTAL ADJUDICATED: KAPPA2 IS 0, | Gate 715: programme-derived compact bath IV -- the sigma=0/pm1 cur | `SIGMA_ZERO_CURVATURE_SEAGULL_ADJUDICATION_GATE_v94.md` |
| 714 |  | G -- COMPACT LEADING-LOG FIXED POINT DERIVED: THE TOWER LOG IS EXA | Gate 714: programme-derived compact bath III -- the leading-log co | `COMPACT_LEADING_LOG_COLLISION_FIXED_POINT_GATE_v94.md` |
| 713 |  | P -- GAUGE PAIR TERM DERIVED: THE TOWER PAIR CONSTANT CONVERGES TO | Gate 713: programme-derived compact bath II -- the gauge-tower pai | `GAUGE_TOWER_PAIR_PLASMA_GATE_v94.md` |
| 712 |  | D -- ONE-LOOP COMPACT FERMIONIC RESPONSE DERIVED: PURE POINT WITH  | Gate 712: programme-derived compact bath I -- one-loop KMS respons | `PROGRAMME_KMS_FERMION_RESPONSE_GATE_v94.md` |
| 711 |  | R -- CONDITIONAL COMPACT SPHALERON RATE: LANGER--GOLDSTONE PREFACT | Gate 711: overdamped Langer--Kramers assembly of the compact sphal | `OVERDAMPED_LANGER_COMPACT_SPHALERON_RATE_GATE_v94.md` |
| 710 |  | S -- MATCHED STATIC DETERMINANT: FINITE, REGULATOR-INDEPENDENT ONE | Gate 710: matched static sector -- dimensionally reduced compact s | `MATCHED_STATIC_SPHALERON_DETERMINANT_GATE_v94.md` |
| 709 |  | F -- FAITHFUL HARD DATA DERIVED; TRIVIAL HARD HOLONOMY SADDLE; SCA | Gate 709: faithful hard-sector census, thermal holonomy saddle and | `FAITHFUL_HARD_SECTOR_HOLONOMY_DEBYE_GATE_v94.md` |
| 708 |  | C -- DECLARED HTL/BODEKER COLOR BATH; CONDITIONAL COMPACT PROJECTI | Gate 708: HTL/Bodeker compact sphaleron bath boundary (v94) | `HTL_BODEKER_COMPACT_SPHALERON_BATH_GATE_v94.md` |
| 707 |  | N -- FIXED-R PURE-POINT / CONTINUUM-LIMIT NO-GO CLASSIFICATION | Gate 707: compact nonhomogeneous sphaleron force spectrum and cont | `COMPACT_NONHOMOGENEOUS_SPHALERON_FORCE_SPECTRAL_GATE_v94.md` |
| 706 |  | N -- CLOSED FLOW / PURE-POINT NO-MARKOV CLASSIFICATION | Gate 706: full homogeneous Lorentzian sphaleron flow and irreversi | `FULL_HOMOGENEOUS_LORENTZIAN_SPHALERON_RATE_BOUNDARY_GATE_v94.md` |
| 705 |  | N -- NORMALIZATION/CHARACTER NO-GO AND CLASSIFICATION | Gate 705: continuum residual BV measure and character-scheme class | `CONTINUUM_RESIDUAL_BV_MEASURE_AND_CHARACTER_GATE_v94.md` |
| 704 |  | H -- JOINT COMPACT HOLONOMY SCALAR / PHYSICAL NORMALIZATION CONDIT | Gate 704: joint faithful endpoint thermal-holonomy BV pushforward  | `JOINT_FAITHFUL_THERMAL_HOLONOMY_PUSHFORWARD_GATE_v94.md` |
| 703 |  | H -- ACTIVE HOLONOMY / FAITHFUL-DESCENT OBSTRUCTION | Gate 703: active (SU(2)_L) thermal-holonomy BV pushforward and fai | `ACTIVE_SU2_THERMAL_HOLONOMY_PUSHFORWARD_GATE_v94.md` |
| 702 |  | F -- ENDPOINT FACTORIZATION / HOLONOMY LINE | Gate 702: endpoint BV jump-block factorization and Polyakov residu | `ENDPOINT_BV_JUMP_BLOCK_FACTORIZATION_GATE_v94.md` |
| 701 |  | H -- HOMOGENEOUS SCALAR / CONTINUUM FIREWALL | Gate 701: homogeneous equivariant BV stationary phase and residual | `HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md` |
| 700 |  | L -- INTRINSIC RESIDUAL LINE / CANONICAL-SCALAR OBSTRUCTION | Gate 700: stratified residual BV half-density and scalar-weight ob | `STRATIFIED_RESIDUAL_BV_HALF_DENSITY_GATE_v94.md` |
| 699 |  | E -- ENDPOINT LOCAL QME | Gate 699: full-category renormalization descent to the reducible e | `FULL_CATEGORY_REDUCIBLE_QME_DESCENT_GATE_v94.md` |
| 698 |  | C -- CONDITIONAL ENDPOINT EXTENSION; SCHEME DESCENT OPEN | Gate 698: reducible benchmark endpoints -- local generic completio | `REDUCIBLE_ENDPOINT_LOCAL_QME_GATE_v94.md` |
| 697 |  | M -- MATTER-INCLUSIVE LOCAL QME; METRIC-EFT BOUNDARY | Gate 697: local-causal chiral Yang--Mills BV/QME theorem and metri | `LOCAL_CAUSAL_CHIRAL_YANG_MILLS_QME_GATE_v94.md` |
| 696 |  | C -- CAUSAL/FOURIER PASS AND NULL-JORDAN SPECTRAL OBSTRUCTION | Gate 696: nonminimal Lorentzian \(\xi\)-family -- causal propagati | `NONMINIMAL_LORENTZIAN_XI_COMPLEX_POWER_GATE_v94.md` |
| 695 |  | A -- compact retained-\(B\) paired Berezinian in the declared stra | Gate 695: retained-\(B\) mixed-order BV Berezinian on the compact  | `RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md` |
| 694 |  | B -- exact reduced determinant/dynamics theorem; stable-YM no-go | Gate 694: quotient sphaleron determinant, dynamics, Nielsen identi | `SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md` |
| 693 |  | A -- OFF-FLAT A4/DAI--FREED BENCHMARK CONSTRUCTED | Gate 693: off-flat on-shell Dirac--BV \(a_4\) bridge and Dai--Free | `OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md` |
| 692 |  | P -- NORMALIZED DAI--FREED TRANSPORT CONSTRUCTED | Gate 692: five-dimensional Dai--Freed transport and phase normaliz | `FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md` |
| 691 |  | T -- THERMAL PHASE TRIVIAL / VACUUM PHASE SEPARATE | Gate 691: determinant-line and eta phase for the Gate-690 flat pai | `RELATIVE_DETERMINANT_LINE_ETA_PHASE_GATE_v94.md` |
| 690 |  | A -- RIGOROUS PARITY-EVEN RELATIVE SYSTEM | Gate 690: one ultrastatic relative Lorentzian Dirac--BV system on  | `ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md` |
| 688 |  | Z -- SCOPED AND FROZEN; 689 armed (scout expects DECLINE with the | Gate 688: P-ANOM scoping — can 685's conditional reading be promot | `PANOM_SCOPING_GATE_v94.md` |
| 687 |  | G -- GAPPED: no new light modes at the wall; the McKay prediction | Gate 687: the stratum computation — spectra and the functional ON  | `STRATUM_COMPUTATION_GATE_v94.md` |
| 686 |  | M -- MAPPED | Gate 686: the Q₈/framing census — the committed structure no consu | `Q8_FRAMING_CENSUS_GATE_v94.md` |
| 685 |  | NT -- NONTRIVIAL CLASS (k = +-1; two routes; orientation covariant | Gate 685: the categorical class — is the committed deck Z₃ anomalo | `CATEGORICAL_CLASS_GATE_v94.md` |
| 684 |  | S -- SURVIVES-WITH-NEW-CONTENT (A1 strata, deck-charged localized | Gate 684: the stratum census — what geometry do the valley's walls | `STRATUM_CENSUS_GATE_v94.md` |
| 683 |  | AD -- P-GMA ADOPTED (curation-plus); P-DTN DECLINED; W-AC CLOSED | Gate 683: W-AC adjudication — P-GMA and P-DTN, adopt or decline (v | `AC_ADJUDICATION_GATE_v94.md` |
| 682 |  | N -- NOTHING FORCED: the continuous matching layer pins no | Gate 682: P-DTN forcing — does the continuous matching layer pin a | `PDTN_FORCING_GATE_v94.md` |
| 681 |  | CAL-PASS -- THE MUST-PASS PASSES: g.626 and g.628 reproduced; the | Gate 681: P-DTN calibration — does the matching machinery's topolo | `PDTN_CALIBRATION_GATE_v94.md` |
| 680 |  | F1 -- F-A1 FORCED AT CLASS GRADE; F-A2 NOT FORCED: the GMA | Gate 680: P-GMA forcing — does the flow-geometric condition cut th | `PGMA_FORCING_GATE_v94.md` |
| 679 |  | CAL-PASS -- THE MUST-PASS PASSES: declared state passes; trivialit | Gate 679: P-GMA calibration — does the declared state pass on the  | `PGMA_CALIBRATION_GATE_v94.md` |
| 678 |  | Z -- SCOPED AND FROZEN WITH THREE NAMED EXCEPTIONS; both tracks | Gate 678: W-AC scoping — do the state law and the weld law have co | `AC_PACKAGE_SCOPING_GATE_v94.md` |
| 677 |  | D -- ADOPTION DECLINED AS CURATION; WORKPLAN CLOSED | Gate 677: P-CWU adjudication — adopt or decline (v94) | `CW_UNIVERSALITY_ADJUDICATION_GATE_v94.md` |
| 675 |  | FAMILY -- K-FAM fires (non-isolated or degenerate critical set) | Gate 675: THE FORCING TEST — does the CW selector pick a point on  | `CW_UNIVERSALITY_FORCING_GATE_v94.md` |
| 674 |  | CAL-PASS -- THE MUST-PASS PASSES: sc.233 T9 and sc.237 T19 | Gate 674: P-CWU calibration — does the frozen method reproduce its | `CW_UNIVERSALITY_CALIBRATION_GATE_v94.md` |
| 673 |  | Z -- SCOPED AND FROZEN: all grounding quotations verify; the five | Gate 673: P-CWU scoping — is the CW selector promotable to a law o | `CW_UNIVERSALITY_SCOPING_GATE_v94.md` |
| 672 |  | E -- EMPTY: the kill fires; no single projection datum in the | Gate 672: the R1 search — one projection datum for the 10+1? (v94) | `R1_SEARCH_GATE_v94.md` |
| 671 |  | S-STANDING -- Euler 24 not found by the registered needles | Gate 671: R3 — are both 24s committed, and what would link them? ( | `R3_INSTANTON_CONDITION_GATE_v94.md` |
| 670 |  | PD -- PARTIALLY DISCHARGED IN-RECORD | Gate 670: R2 — disc-counting vs index-counting: how far apart in-r | `R2_GENERATION_PRINCIPLE_GATE_v94.md` |
| 669 | STALE | N -- RESIDUE STANDS, SHARPENED | Gate 669: R1 — can the committed Z3 project out the 10+1 of the 27 | `R1_MATTER_FRAME_GATE_v94.md` |
| 668 |  | PM -- PARTIAL MATCH; THREE RESIDUES NAMED | Gate 668: the heterotic cross-check census — resemblance or identi | `HETEROTIC_CROSSCHECK_GATE_v94.md` |
| 667 |  | M -- STRUCTURAL MATCH CATALOGUED (judgment-tagged) | Gate 667: the embedding catalogue — is the discrete stack heteroti | `EMBEDDING_CATALOGUE_GATE_v94.md` |
| 666 |  | Z -- ZERO CONSTRAINED | Gate 666: inflow-bootstrap counting — do the committed inflow/η/in | `INFLOW_BOOTSTRAP_COUNT_GATE_v94.md` |
| 665 |  | D -- W-MOD ADOPTION DECLINED AS CURATION; WORKPLAN CLOSED | Gate 665: W-MOD adjudication — adopt or decline (v94) | `WMOD_ADJUDICATION_GATE_v94.md` |
| 664 |  | N -- NOTHING FORCED: all three frozen candidates fail by committed | Gate 664: W-MOD — THE FORCING TEST (v94) | `WMOD_FORCING_GATE_v94.md` |
| 663 |  | CAL-PASS -- CALIBRATION PASSED; GATE 664 IS ARMED | Gate 663: W-MOD calibration — does the declared state's modular fl | `WMOD_CALIBRATION_GATE_v94.md` |
| 662 |  | X -- SCOPED AND FROZEN WITH TWO NAMED META-EXCEPTIONS | Gate 662: W-MOD scoping — is the safe class modular data, exactly? | `WMOD_SCOPING_GATE_v94.md` |
| 661 |  | K -- NO COMMITTED MECHANISM: the sum could only enter as new decla | Gate 661: the two-instanton scope check — does the committed recor | `TWO_INSTANTON_SCOPE_GATE_v94.md` |
| 660 |  | A because the forcing test matched "EXIT F" in 656's REGISTERED-ex | Gate 660: P-REL adjudication — adopt or decline (v94) | `PREL_ADJUDICATION_GATE_v94.md` |
| 658 |  | C -- COVERED: TARGET 2 IS DEAD; 659 does not run; 660 is determine | Gate 658: P-REL W2 scope check — is a Weyl-sector scalar spectrum  | `PREL_W2_SCOPE_CHECK_GATE_v94.md` |
| 656 |  | N -- NO MATCH: TARGET 1 IS DEAD; gate 657 does not run; | Gate 656: P-REL W1 — the size census: is `ln(Λ_det/v)` a frozen re | `PREL_W1_SIZE_CENSUS_GATE_v94.md` |
| 655 |  | Z -- INVENTORY FROZEN | Gate 655: P-REL W0 — axioms, sector pairs, and the FROZEN exponent | `PREL_W0_FROZEN_INVENTORY_GATE_v94.md` |
| 654 |  | A -- LAW-CANDIDATE | Gate 654: the relative-invariants principle — law-candidate or cur | `RELATIVE_INVARIANTS_SCOPING_GATE_v94.md` |
| 653 |  | F -- FRAGMENT MAPPED; THE IMPORT IS LOAD-BEARING, NOT A WRONG TURN | Gate 653: the ADE-free fragment — what survives if the K3/ADE impo | `ADE_FREE_FRAGMENT_GATE_v94.md` |
| 652 |  | K -- CONTAINED | Gate 652: the ζ-exposure census — how far does the Gate-638/650 ma | `ZETA_EXPOSURE_CENSUS_GATE_v94.md` |
| 651 |  | Q -- PHYSICAL MEMBER QUANTIFIED | Gate 651: the complete deviation census — computing the physical m | `PHYSICAL_MEMBER_CENSUS_GATE_v94.md` |
| 650 |  | E -- EDGE-CARRIED; THE REINSTATEMENT CONDITION CANNOT BE MET WITHI | Gate 650: the IR-controlled first-principles evaluation — can any  | `IR_HOLONOMY_FIRST_PRINCIPLES_GATE_v94.md` |
| 649 |  | R -- RELOCATED AND CIRCULAR | Gate 649: is the coset sector forced to `ε = I` on the bubbles? (v | `COSET_FLATNESS_GATE_v94.md` |
| 648 |  | M -- GAP MOVED TO THE COSET-SCALAR KINETIC DENSITY | Gate 648: what is the trace variation of the committed `a_2` conte | `A2_TRACE_CONTENT_GATE_v94.md` |
| 647 | STALE | H -- A PREMISE STILL MISSING | Gate 647: are Gate 646's premises supplied? (v94) | `PREMISE_SUPPLY_GATE_v94.md` |
| 646 |  | H -- HYPOTHESES MISSING | Gate 646: does the trace of the field equations bound `∫R²`? (v94) | `TRACE_EQUATION_GATE_v94.md` |
| 645 |  | W -- THE ACTION IS THE WEYL FUNCTIONAL | Gate 645: is the reduced action bounded below? — and what it turns | `WEYL_FUNCTIONAL_GATE_v94.md` |
| 644 |  | R -- REDUCTION ONLY | Gate 644: the `Riem ∈ L²` reduction — what exactly is missing? (v9 | `RIEM_L2_REDUCTION_GATE_v94.md` |
| 643 |  | N -- NO SURVIVOR (wider negative, not impossibility) | Gate 643: the compactness census — is there a non-circular source  | `COMPACTNESS_CENSUS_GATE_v94.md` |
| 642 |  | K -- INPUT, CONSEQUENCE-FREE, CONSISTENT | Gate 642: the Krein/domain item — input, consequence, and the Π₁-v | `KREIN_DOMAIN_AUDIT_GATE_v94.md` |
| 641 |  | F -- FIXED, NOT CHOSEN | Gate 641: the APS/Chern--Simons phase ledger — chosen, fixed, or a | `PHASE_LEDGER_AUDIT_GATE_v94.md` |
| 640 |  | S -- SPLIT: CONSEQUENCE-FREE FOR THE DETERMINANT, LIVE AT THE WALL | Gate 640: is `B_APS/F` an input, or a theorem in disguise? (v94) | `BOUNDARY_CONDITION_PROVENANCE_GATE_v94.md` |
| 639 |  | S -- LICENCE SOUND, AND STRONGER THAN ADVERTISED | Gate 639: auditing clause (D5) and the cutoff-moment ledger (v94) | `D5_MOMENT_LEDGER_AUDIT_GATE_v94.md` |
| 638 |  | S -- SPECTRAL ACTION MANDATES THE CUTOFF READING | Gate 638: which prescription does the spectral action mandate? (v9 | `SPECTRAL_PRESCRIPTION_GATE_v94.md` |
| 637 |  | U -- LOG UNIVERSAL | Gate 637: the two-regulator test — is the Z3-split logarithm schem | `TWO_REGULATOR_GATE_v94.md` |
| 636 |  | E -- EXPOSED; GATE 635's EXIT H RESOLVED | Gate 636: the provenance of `A_DET = 28.621`, and the resolution o | `ADET_PROVENANCE_GATE_v94.md` |
| 635 |  | H -- UNDETERMINED: A_DET's PROVENANCE NOT FIXED BY THE RECORD | Gate 635: is the prescription question observable at all? (v94) | `PRESCRIPTION_ABSORBABILITY_GATE_v94.md` |
| 634 |  | P | Gate 634: the L/R channel — does the Z3 grading source a non-unive | `LR_CHANNEL_SPLIT_GATE_v94.md` |
| 633 |  | P | Gate 633: the Z3-split first moment — threshold constant or non-un | `Z3_SPLIT_FIRST_MOMENT_GATE_v94.md` |
| 632 |  | A -- CURVED-FIBRE LICHNEROWICZ COMPUTED | Gate 632: the curved-fibre Lichnerowicz endomorphism (v94) | `CURVED_FIBRE_LICHNEROWICZ_GATE_v94.md` |
| 631 |  | A -- CEILING CURVE COMPUTED | Gate 631: the admissible-envelope ceiling (v94) | `ADMISSIBLE_ENVELOPE_CEILING_GATE_v94.md` |
| 630 |  | K -- COMMON-ENVELOPE CLASS EXCLUDED ON THE COMMITTED PRIMARY | Gate 630: the profile-independent ceiling on the cap ratio (v94) | `PROFILE_INDEPENDENT_CEILING_GATE_v94.md` |
| 629 |  | A -- CORE EXPONENT FIXED | Gate 629: the charged core exponent from Molien data (v94) | `MOLIEN_CORE_EXPONENT_GATE_v94.md` |
| 628 |  | C | Gate 628: the canonical index on the cap (v94) | `CANONICAL_CAP_INDEX_GATE_v94.md` |
| 627 |  | A -- CHARACTER SUM AGREES | Gate 627: the boundary character sum and its agreement with the la | `BOUNDARY_CHARACTER_SUM_GATE_v94.md` |
| 626 |  | A -- LINKING DEFECT FIXED | Gate 626: the charged linking defect of the APS problem (v94) | `CHARGED_LINKING_DEFECT_GATE_v94.md` |
| 625 |  | A -- FORMAL NEIGHBOURHOOD VANISHING | Gate 625: formal-neighbourhood vanishing for the selected charged  | `FORMAL_NEIGHBOURHOOD_VANISHING_GATE_v94.md` |
| 624 |  | A -- REPRESENTATIVE SELECTED | Gate 624: McKay selection of the charged representative (v94) | `MCKAY_REPRESENTATIVE_SELECTION_GATE_v94.md` |
| 623 |  | A -- CENSUS COMPLETE | Gate 623: charged cohomology census on the exceptional configurati | `CHARGED_COHOMOLOGY_CENSUS_GATE_v94.md` |
| 622 |  | A -- CHARGED LINES REALIZED ON THE TUBE | Gate 622: the charged coefficient lines realized on the certified  | `CHARGED_COEFFICIENT_LINES_ON_TUBE_GATE_v94.md` |
| 621 |  | A -- CANONICAL VOLUME PRODUCTIZED ON THE TUBE | Gate 621: canonical holomorphic 2-form and Ricci-flat volume on th | `CANONICAL_VOLUME_ON_TUBE_GATE_v94.md` |
| 620 |  | A -- EMBEDDED TUBULAR RADIUS | Gate 620: fifteen-arm source-to-ambient tubular evaluator (v94) | `FIFTEEN_ARM_SOURCE_TO_AMBIENT_GATE_v94.md` |
| 619 |  | A -- EDGE EXHAUSTION READY | Gate 619: principal/exceptional intended-edge exhaustion (v94) | `PRINCIPAL_EXCEPTIONAL_EDGE_EXHAUSTION_GATE_v94.md` |
| 618 |  | H -- EXCEPTIONAL-STRATIFICATION HARD STOP | Gate 618: exceptional-stratified tubular embedding (v94) | `EXCEPTIONAL_STRATIFIED_TUBULAR_EMBEDDING_GATE_v94.md` |
| 617 |  | H -- EQUATION-AWARE HARD STOP | Gate 617: equation-aware tubular separation (v94) | `EQUATION_AWARE_TUBULAR_SEPARATION_GATE_v94.md` |
| 616 |  | H -- AMBIENT-FOOTPRINT HARD STOP | Gate 616: ambient-footprint tubular embedding (v94) | `AMBIENT_FOOTPRINT_TUBULAR_EMBEDDING_GATE_v94.md` |
| 615 |  | A, 29/29 checks passed | Gate 615: Rees global-descent completion (v94) | `REES_GLOBAL_DESCENT_COMPLETION_GATE_v94.md` |
| 614 |  | H -- GLOBAL EMBEDDING HARD STOP | Gate 614: global \(E_6\) tubular-embedding repair (v94) | `GLOBAL_E6_TUBULAR_EMBEDDING_GATE_v94.md` |
| 613 |  | B, 28/29 checks passed | Gate 613: iterated Rees--Fubini--Study Kähler metric (v94) | `ITERATED_REES_FS_KAHLER_GATE_v94.md` |
| 612 |  | H -- QUANTITATIVE HARD STOP | Gate 612: quantitative embedded \(E_6\) tubular radius (v94) | `QUANTITATIVE_E6_TUBULAR_RADIUS_GATE_v94.md` |
| 611 |  | P -- PROVENANCE/SCOPE FAILURE: | Gate 611: embedded E6 tubular-match audit (v94) | `EMBEDDED_E6_TUBULAR_MATCH_GATE_v94.md` |
| 610 |  | P: | Gate 610: cutoff Kähler-candidate and Chern-connection evaluator ( | `BENCHMARK_KAHLER_CONNECTION_EVALUATOR_GATE_v94.md` |
| 609 |  | A -- ABSTRACT BENCHMARK | Gate 609: abstract \(E_6\) plumbing/collar benchmark (v94) | `PLUMBING_COLLAR_BENCHMARK_GATE_v94.md` |
| 608 |  | P: | Gate 608: terminal K3 atlas evaluator (v94) | `TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md` |
| 607 |  | P: | Gate 607: fixed partial-E6 K3 and Wilson-complement construction ( | `PARTIAL_E6_K3_WILSON_CONSTRUCTION_GATE_v94.md` |
| 606 |  | T -- LOCAL \(E_6\) QUOTIENT REALIZED; CAP KERNEL ZERO; WILSON/POIS | Gate 606: resolved-\(E_6\) APS profile realizability | `RESOLVED_E6_APS_PROFILE_REALIZABILITY_GATE_v94.md` |
| 605 |  | I -- INDEX ONLY / TRANSMISSION ALTERNATIVE CONDITIONAL | Gate 605: canonical wall-operator kernel completeness | `CANONICAL_WALL_KERNEL_COMPLETENESS_GATE_v94.md` |
| 604 |  | B — BENCHMARK COMPLETE / WALL SEAM EXPLICIT | Benchmark faithful-quotient EFT/operator package (v94) — REGISTRAT | `BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md` |
| 603 |  | N -- NO NATURAL OBSERVER/FOLIATION; EXACT CONDITIONAL HDA MATCH; Z | Lambda/HDA bridge necessity gate (v94) -- REGISTRATION WRITTEN BEF | `LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md` |
| 602 |  | RELATIVE-ONLY / NO ZERO-COST STRICT REPAIR | Finite KO-6 minimal-repair classification gate (v94) — REGISTRATIO | `FINITE_KO6_MINIMAL_REPAIR_CLASSIFICATION_GATE_v94.md` |
| 601 |  | PROPAGATED / RELEASE VERIFIED | Lorentzian \(a_4\) and BV/BRST propagation gate (v94) | `LORENTZIAN_A4_BV_PROPAGATION_GATE_v94.md` |
| 600 |  | O | BV/BRST Lorentzian supertrace gate | `BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md` |
| 599 |  | L | Lorentzian Dirac \(a_4\) Yang--Mills gate | `LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md` |
| 598 |  | PROPAGATED / RELEASE VERIFIED | Frontier mechanism propagation gate (v94) | `FRONTIER_MECHANISM_PROPAGATION_GATE_v94.md` |
| 597 |  | R -- RESTRICTED SCALAR/SINGLE-DIRAC-SQUARE LOCAL DENSITY ONLY; FUL | Restricted microlocal Lorentzian spectral-action gate | `RESTRICTED_MICROLOCAL_LORENTZIAN_SPECTRAL_ACTION_GATE_v94.md` |
| 596 | STALE | REUSED/RESTRICTED-DIRECT EQUALITY CLASS LEAST IN REGISTERED | Minimal physical-extension classification (v94) — REGISTRATION WRI | `MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md` |
| 595 |  | NO SELECTOR — INTERACTIONS BREAK, with a conditional family-blind  | Family-commutant / no-global-symmetry selector gate (v94) — REGIST | `FAMILY_COMMUTANT_NO_GLOBAL_SYMMETRY_GATE_v94.md` |
| 594 |  | PROPAGATED / RELEASE VERIFIED | Frontier triptych propagation gate (v94) | `FRONTIER_TRIPTYCH_PROPAGATION_GATE_v94.md` |
| 593 |  | INPUT / ANOMALY-BLIND — GLOBAL FORM AND GENUINE LINES ARE NOT SELE | Global-form, genuine-line and combined-anomaly filter (v94) — REGI | `GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md` |
| 593 |  |  | Global completion of quantum Gate 4 (SC258) | `GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md` |
| 592 |  | CONDITIONAL / RESTATEMENT ONLY, with the registered WRONG-MODULE w | Operator-algebraic cover-primitivity gate (v94) — REGISTRATION WRI | `OPERATOR_ALGEBRAIC_COVER_PRIMITIVITY_GATE_v94.md` |
| 591 |  | A -- HOMOGENEOUS SPIN BUNDLE EXISTS; ONLY AUXILIARY POLARIZED CLOS | Physical curved-fibre Krein--Dirac well-posedness gate | `PHYSICAL_KREIN_DIRAC_WELLPOSEDNESS_GATE_v94.md` |
| 590 |  | NO TRACE-WEIGHT RESCUE | Finite-triple trace-weight and vacuum gate (v94) — REGISTRATION WR | `FINITE_TRIPLE_WEIGHT_VACUUM_GATE_v94.md` |
| 589 |  | FAMILY/COMMUTANT ONLY | APS/Berry curvature-span gate (v94) — REGISTRATION WRITTEN BEFORE  | `APS_BERRY_CURVATURE_SPAN_GATE_v94.md` |
| 588 |  | HKT CONDITIONAL MATCH -- NO LEDGER REDUCTION | HKT lambda-selector gate (v94) — REGISTRATION WRITTEN BEFORE EVALU | `HKT_LAMBDA_SELECTOR_GATE_v94.md` |
| 587 |  | N -- OLD SPINOR PROOF FAILS; PRODUCT/WICK CONDITIONAL NEGATIVE; PH | Curved-fibre spinor-operator gate | `CURVED_FIBRE_SPINOR_OPERATOR_GATE_v94.md` |
| 586 |  | SEMANTIC PROPAGATION COMPLETE / RELEASE VERIFIED | FOUNDATION SEMANTIC PROPAGATION GATE -- v94 | `FOUNDATION_SEMANTIC_PROPAGATION_GATE_v94.md` |
| 585 |  | RESET COHERENT | Foundation reset integrity gate (v94) — REGISTRATION WRITTEN BEFOR | `FOUNDATION_RESET_GATE_v94.md` |
| 584 |  | NOT FORCED / PRIMITIVITY SUFFICIENT | Rank-free family module and cover-primitivity gate (v94) — REGISTR | `RANK_FREE_FAMILY_MODULE_GATE_v94.md` |
| 583 |  | OUT — 0 of 60 declared band cells reach the island; every committe | The kernel island test (v94) — REGISTRATION WRITTEN BEFORE EVALUAT | `KERNEL_ISLAND_TEST_GATE_v94.md` |
| 582 |  | 1 — CONSTRUCTED | The cap-kernel construction gate (v94) — REGISTRATION WRITTEN BEFO | `CAP_KERNEL_CONSTRUCTION_GATE_v94.md` |
| 581 |  | 1 — THE CENSUS CLOSES. (r₁, r₂) need NO absolute normalization; th | The cap-kernel cancellation scout (v94) — REGISTRATION WRITTEN BEF | `CAP_KERNEL_CANCELLATION_SCOUT_GATE_v94.md` |
| 580 |  | S− by the frozen criterion — the STRUCTURE is retrodicted at commi | The incidence-structure test (v94) — REGISTRATION WRITTEN BEFORE E | `INCIDENCE_STRUCTURE_GATE_v94.md` |
| 579 |  | X — THE RULE IS DATA-EXCLUDED AT LEADING ORDER — but by a hair, an | The graded-orbit solar scan (v94) — REGISTRATION WRITTEN BEFORE EV | `GRADED_ORBIT_SOLAR_GATE_v94.md` |
| 578 |  | T — THE PRICING TABLE IS COMPLETE; THE ORPHAN CONFIRMED. No postul | The P-Conf pinning test (v94) — REGISTRATION WRITTEN BEFORE EVALUA | `PCONF_PINNING_GATE_v94.md` |
| 577 |  | T — THE CONDITIONAL TABLE IS COMPLETE; THE RETRODICTION BANKED. Th | The P-A4 conditional table (v94) — REGISTRATION WRITTEN BEFORE EVA | `A4_ASSOCIATOR_CONDITIONAL_GATE_v94.md` |
| 576 |  | N — THE DICHOTOMY; P-CONF NAMED WITH THREE CONSUMERS | The boundary-net scoping gate (v94) — REGISTRATION WRITTEN BEFORE  | `BOUNDARY_NET_SCOPING_GATE_v94.md` |
| 575 |  | N — TWO-HORN NEGATIVE; THE δ_EW MECHANISM NAMED | The bosonic Krein grading gate (v94) — REGISTRATION WRITTEN BEFORE | `BOSONIC_KREIN_GRADING_GATE_v94.md` |
| 574 |  | N — PRODUCT 2-GROUP; I3 IRREDUCIBILITY EXTENDS; THE A4 RHYME RECOR | The deck×colour two-group gate (v94) — REGISTRATION WRITTEN BEFORE | `TWO_GROUP_POSTNIKOV_GATE_v94.md` |
| 573 |  | N — THE THREE-LAYER η-BLINDNESS. The reversed scout held | The instanton η-lifting scout (v94) — REGISTRATION WRITTEN BEFORE  | `INSTANTON_ETA_LIFTING_GATE_v94.md` |
| 572 |  | R — g.571's FINDING 1 IS RETRACTED. prop:Hessian-trivial is CORREC | The Hessian weight-matrix audit — g.571's FINDING 1 under attack ( | `HESSIAN_WEIGHT_AUDIT_GATE_v94.md` |
| 571 | RETRACTED | N — THE TWO-WALL NO-GO**, reached through a fired-and- adjudicated | The Hosotani transmutation probe (v94) — REGISTRATION WRITTEN BEFO | `HOSOTANI_TRANSMUTATION_GATE_v94.md` |
| 570 |  | C — STRUCTURALLY CLOSED. The registration-time reversal of the con | The modular/crossed-product CC scoping gate (v94) — REGISTRATION W | `MODULAR_CC_SCOPING_GATE_v94.md` |
| 569 |  | N — THE TWO-WALL NO-GO | The (7,7) MW descent — the stretch gate (v94) — REGISTRATION WRITT | `MW_DESCENT_STRETCH_GATE_v94.md` |
| 568 |  | 1 — NO OBSTRUCTION; THE OPEN ITEM RESOLVES** (modulo the quarantin | The B(T*×G_SM) physics gate — the open-item adjudication (v94) — R | `BORDISM_PHYSICS_ADJUDICATION_GATE_v94.md` |
| 567 |  | 1 — FULL DETECTION | The T* detection gate — generators, extensions, and the eta batter | `BORDISM_TSTAR_DETECTION_GATE_v94.md` |
| 566 |  | 1 — THE SKELETON STANDS | The T* bordism scout — the Ω^spin_d(BT*) skeleton, d ≤ 5 (v94) — R | `BORDISM_TSTAR_SCOUT_GATE_v94.md` |
| 565 |  | E | The inflow-chain attack map (v94) — full input/assumption audit of | `INFLOW_CHAIN_ATTACK_MAP_v94.md` |
| 565 |  | S: | The (5,0) completion and the extension (v94) — REGISTRATION WRITTE | `LENS_FIVE_ZERO_EXTENSION_GATE_v94.md` |
| 564 |  | M | The n = 50 uniform-measure ensemble (v94) — REGISTRATION WRITTEN B | `UNIFORM_MEASURE_ENSEMBLE_GATE_v94.md` |
| 563 |  | M: | The defect-saddle scoping gate (v94) — REGISTRATION WRITTEN BEFORE | `DEFECT_SADDLE_SCOPING_GATE_v94.md` |
| 562 |  | B (surprise, positive): | The Krein-graded quadratic supertrace (v94) — REGISTRATION WRITTEN | `KREIN_QUADRATIC_SUPERTRACE_GATE_v94.md` |
| 561 |  | C (surprise, intrinsic branch lives): | The orbifold-point reading of η (v94) — REGISTRATION WRITTEN BEFOR | `ORBIFOLD_POINT_READING_GATE_v94.md` |
| 560 |  | U — UNDERDETERMINED: | The inflow adversarial gate (v94) — REGISTRATION WRITTEN BEFORE EV | `INFLOW_ADVERSARIAL_GATE_v94.md` |
| 559 | SUPERSEDED | 2 — K3. Exit 3 — K2. Exit 4 — K1/K4 | The D-block consequence gate (v94) — REGISTRATION WRITTEN BEFORE E | `DBLOCK_CONSEQUENCE_GATE_v94.md` |
| 558 | RETRACTED | 2 — K2. Exit 3 — K3. Exit 4 — K1/K4 | The 13D tangential boundary reduction (v94) — REGISTRATION WRITTEN | `TANGENTIAL_BOUNDARY_REDUCTION_GATE_v94.md` |
| 557 |  | 2 — K2. Exit 3 — K3. Exit 4 — machinery | The 13D boundary-term scout (v94) — REGISTRATION WRITTEN BEFORE EV | `BOUNDARY_TERM_SCOUT_GATE_v94.md` |
| 556 |  | 2 — K2. Exit 3 — K3. Exit 4 — machinery | The anomaly-inflow feasibility probe (v94) — REGISTRATION WRITTEN  | `INFLOW_FEASIBILITY_GATE_v94.md` |
| 555 |  | 4 — machinery | The single-object test (v94) — REGISTRATION WRITTEN BEFORE EVALUAT | `SINGLE_OBJECT_GATE_v94.md` |
| 554 |  | 1 — THE SPECIFICATION THEOREM | The specification theorem (v94) — REGISTRATION WRITTEN BEFORE EVAL | `SPECIFICATION_THEOREM_GATE_v94.md` |
| 553 |  | 2 — THE 5d DAI–FREED ANOMALY IS BLIND TO A5 (K3). The last named r | The 5d Dai–Freed route to A5 (v94) — REGISTRATION WRITTEN BEFORE E | `DAI_FREED_A5_GATE_v94.md` |
| 552 |  | 2 — η IS A FLAT DIRECTION OF THE COMMITTED ACTION (K3) | Can anything stabilise the cap Kähler moduli η? (v94) | `CAP_KAHLER_STABILISATION_GATE_v94.md` |
| 551 |  | 4 — MACHINERY | Is ε a modulus or a scale? — and did gate 550 conflate them? | `EPSILON_SCALE_GATE_v94.md` |
| 550 | STALE | 2, K2 FIRED | Are the committed 449/451 functionals ε-stable? (v94) | `MODULI_STABILITY_GATE_v94.md` |
| 549 |  | 3, K3 FIRED | Can the cap normalization be reached without the PDE stack? (v94) | `PDE_FREE_NORMALIZATION_GATE_v94.md` |
| 548 |  | 3 — RESTATEMENT WITH A PRICE (K4). Cyclicity is NOT independently  | Is discriminant-group cyclicity independently motivated? (v94) | `CYCLICITY_MOTIVATION_GATE_v94.md` |
| 547 |  | 2 — ROW 8 RESCOPED. K3 fired; K4 did not | Row 8 under continuous phases (v94) — REGISTRATION WRITTEN BEFORE  | `ROW8_CONTINUOUS_PHASES_GATE_v94.md` |
| 546 |  | 1 — NOT DETERMINED (K4). The committed chain assigns the disconnec | Is `n_char = disc(cap)` well posed for a disconnected cap? (v94) | `NCHAR_WELLPOSEDNESS_GATE_v94.md` |
| 545 |  | 3 — FAMILY NO-GO (K4). The bordism/additive route cannot exclude t | The premise-(b) bordism attack (v94) — REGISTRATION WRITTEN BEFORE | `PREMISE_B_BORDISM_GATE_v94.md` |
| 544 |  | 1 — THE REALITY NO-GO. A5 is CERTIFIED IRREDUCIBLE relative to the | The A5 reality no-go (v94) — REGISTRATION WRITTEN BEFORE EVALUATIO | `A5_REALITY_NOGO_GATE_v94.md` |
| 543 |  | 3 — K4 FIRED. The spacetime orientation does NOT fill A5. The ledg | The A5 orientation test (v94) — REGISTRATION WRITTEN BEFORE EVALUA | `A5_ORIENTATION_TEST_GATE_v94.md` |
| 542 |  | 4 BY THE LETTER (the C2 control failed), with the recorded content | The cap-normalization charge-resolution gate (v94) — REGISTRATION  | `CAP_NORMALIZATION_GATE_v94.md` |
| 541 |  | 3 — defect found | Artifact hygiene before deposit — citations and the unswept sector | `ARTIFACT_HYGIENE_GATE_v94.md` |
| 540 |  | 4 — mixed/indeterminate | Leptonic CP — is the cap map's reality forced, or chosen? | `LEPTONIC_CP_REALITY_GATE_v94.md` |
| 539 |  | 3 — no positive | Route A as a positive result — what does one declared connection b | `ROUTE_A_POSITIVE_GATE_v94.md` |
| 538 |  | 3 — bound fails or is vacuous | The naturality bound — how large a gauge group can a metric carry? | `NATURALITY_BOUND_GENERAL_GATE_v94.md` |
| 537 |  | 2 — NARROW AND CERTIFY | Certify or withdraw C2 — the orbifold/Morse equivalence | `C2_EQUIVALENCE_GATE_v94.md` |
| 536 |  | 2 — PREMISE (b) CONFIRMED AS THE SOLE BARRIER | The A₂+A₂ Nikulin glue check — is premise (b) relieved? | `NIKULIN_GLUE_A2A2_GATE_v94.md` |
| 535 |  | 1 — CONFIRMED NEGATIVE, AND STRENGTHENED | The Hartle–Hawking spectrum: asymptotic test | `HH_SPECTRUM_ASYMPTOTIC_GATE_v94.md` |
| 534 | RETRACTED | 1 — ONE-PARAMETER SECTOR, WITH K4'S RETRACTION ATTACHED | The sector with M_eff free — REGISTRATION BEFORE EVALUATION | `FREE_MEFF_SECTOR_GATE_v94.md` |
| 532 |  | 2 | The A5 reduction step — REGISTRATION BEFORE EVALUATION | `A5_REDUCTION_GATE_v94.md` |
| 530 | VOID | 3, RUN VOID | The branch-contamination audit — REGISTRATION BEFORE CLASSIFICATIO | `BRANCH_CONTAMINATION_AUDIT_GATE_v94.md` |
| 529 |  | 2 — IRREDUCIBLE OBSTRUCTION | The Gauss–Bonnet coercivity check — REGISTRATION BEFORE EVALUATION | `GAUSS_BONNET_COERCIVITY_GATE_v94.md` |
| 528 |  | 1 — THE HYPOTHESIS IS REDUNDANT. K1 did NOT fire. K3 DID | The colour-hypothesis audit — the fifth object | `COLOUR_HYPOTHESIS_AUDIT_GATE_v94.md` |
| 527 |  | 3 FIRED, THEN RESOLVED BY DIAGNOSIS | Extended-observable forward image — REGISTRATION BEFORE EVALUATION | `EXTENDED_OBSERVABLE_FORWARD_IMAGE_GATE_v94.md` |
| 526 |  | 1 — $c\neq0$. A5 IS FILLED | Evaluating c = CS(S³/T*, ρ_R) — REGISTRATION BEFORE EVALUATION | `CS_INVARIANT_EVALUATION_GATE_v94.md` |
| 525 |  | 2 — A5 REDUCED TO ONE NUMBER | The Chern–Simons level / relative-θ gate — REGISTRATION BEFORE EVA | `CS_LEVEL_GATE_v94.md` |
| 524 |  | 3 — A5 STAYS OPEN | The Im(χ₁₆) census — REGISTRATION WRITTEN BEFORE EVALUATION | `IM_CHI16_CENSUS_GATE_v94.md` |
| 523 |  | 2 — NEGATIVE, STRUCTURAL | The bordism/η-obstruction gate — REGISTRATION | `BORDISM_OBSTRUCTION_GATE_v94.md` |
| 522 |  | 3 | The input-ledger repair — REGISTRATION WRITTEN BEFORE CLASSIFICATI | `INPUT_LEDGER_REPAIR_GATE_v94.md` |
| 502 |  | D | The topology/orbifold dependency audit — REGISTRATION WRITTEN BEFO | `TOPOLOGY_DEPENDENCY_AUDIT_GATE_v94.md` |
| 500 |  | 4 | Full marked-K3 period lift and exhaustive root-clearance gate (v94 | `FULL_MARKED_K3_PERIOD_LIFT_ROOT_CLEARANCE_GATE_v94.md` |
| 499 |  |  | Equivariant defect-transgression and indecomposability gate (SC499 | `EQUIVARIANT_DEFECT_TRANSGRESSION_GATE_v94.md` |
| 498 |  |  | Topology-neutral charge and concentration-activation gate (SC498) | `TOPOLOGY_NEUTRAL_CHARGE_CONCENTRATION_GATE_v94.md` |
| 497 | STALE |  | Topology-neutral bubble activation and geometric pinching gate (SC | `TOPOLOGY_NEUTRAL_BUBBLE_ACTIVATION_PINCHING_GATE_v94.md` |
| 496 |  |  | ALE-isotropy inheritance and sharp density gate | `ALE_ISOTROPY_INHERITANCE_DENSITY_GATE_v94.md` |
| 494 |  |  | Metric-fibre \(\mathbb Z_3\) orbifold-realization gate | `METRIC_FIBRE_Z3_ORBIFOLD_REALIZATION_GATE_v94.md` |
| 492 |  |  | Topology-free \(\mathbb Z_3\) activation gate | `TOPOLOGY_FREE_Z3_ACTIVATION_GATE_v94.md` |
| 491 |  |  | Global K3 atlas and metric realization gate (v94) | `GLOBAL_K3_ATLAS_METRIC_REALIZATION_GATE_v94.md` |
| 486 | RETRACTED | 2 — SCHEME-DEPENDENT. K2 did not fire; K3 and K4 fired | The b′/b″ audit — is M_eff derived or scheme-dependent? | `BPP_SCHEME_AUDIT_GATE_v94.md` |
| 480 |  | C -- UNDECIDABLE | The accelerating-epoch census (v94, script 481) | `ACCELERATING_EPOCH_CENSUS_GATE_v94.md` |
| 479 |  | B does not fire --- the interface ledger does not grow | Sigma_p primordial-spectrum census (v94, script 480) | `SIGMA_P_SPECTRUM_CENSUS_GATE_v94.md` |
| 478 |  | 2 — resolved negative in the current pointed/Wilson-framed theory | Physical \(E_6\) diagram-involution quotient adjudication gate (v9 | `E6_PHYSICAL_DIAGRAM_QUOTIENT_ADJUDICATION_GATE_v94.md` |
| 474 |  | 5: exact basis and structural result; generic capability unresolve | Unframed E6 degree-11/12 selector-capability gate (v94) | `UNFRAMED_E6_DEGREE11_12_SELECTOR_GATE_v94.md` |
| 473 | STALE | A, CONVENTION ARTIFACT | Octant divergence adjudication (v94, script 475) | `OCTANT_DIVERGENCE_ADJUDICATION_v94.md` |
| 472 |  | 4 is resolved into EXIT 2 | Cap-constraint forward-image refinement (v94, script 473) | `CAP_CONSTRAINT_FORWARD_IMAGE_REFINEMENT_v94.md` |
| 470 |  | 4 fires and no verdict is recorded | Cap-constraint forward-image gate (v94, script 472) | `CAP_CONSTRAINT_FORWARD_IMAGE_GATE_v94.md` |
| 469 | STALE | D -- ANCHOR FAILURE | Exact S^3/T* degeneracy count and anomaly-scale resolution (v94, s | `EXACT_TSTAR_DEGENERACY_GATE_v94.md` |
| 468 |  | 5 -- external coefficient/family package with unresolved provenanc | Phase-sensitive E6 selector-coefficient and stationary-orbit gate  | `PHASE_SENSITIVE_E6_SELECTOR_COEFFICIENT_GATE_v94.md` |
| 465 |  | 3 -- the auxiliary local affine-\(E_6\) family is constructed and  | Affine-E6 local regulator-family stencil / physical-promotion gate | `AFFINE_E6_LOCAL_REGULATOR_FAMILY_STENCIL_GATE_v94.md` |
| 465 |  | 6 -- nonsmooth crossing | Differentiable completed-wall family / activation gate (v94) | `DIFFERENTIABLE_COMPLETED_WALL_FAMILY_ACTIVATION_GATE_v94.md` |
| 463 |  | 4 -- inconsistent record: | Phase-sensitive completed-wall vacuum-functional gate (v94) | `PHASE_SENSITIVE_WALL_VACUUM_FUNCTIONAL_GATE_v94.md` |
| 462 |  | 3 — resolved input obstruction | Selected spatial-operator package gate (v94) | `SELECTED_SPATIAL_OPERATOR_PACKAGE_GATE_v94.md` |
| 460 |  | 2 — exact algebraic construction / spatial obstruction | Explicit normalized completed-wall kernel/vertex construction (v94 | `COMPLETED_WALL_KERNEL_VERTEX_CONSTRUCTION_GATE_v94.md` |
| 459 |  |  | The full solar-observable and ordering propagation gate (v94) — RE | `SOLAR_FULL_OBSERVABLE_PROPAGATION_GATE_v94.md` |
| 458 |  |  | The normalized five-slot cap-matching identifiability gate (v94) — | `CAP_FIVE_SLOT_MATCHING_IDENTIFIABILITY_GATE_v94.md` |
| 457 |  |  | Boundary-programme verification panel (v94) — REGISTRATION WRITTEN | `BOUNDARY_PROGRAMME_VERIFICATION_PANEL_v94.md` |
| 456 |  | 4 -- the full effective functional is underdetermined | Full-Majorana K3/ALE vacuum-functional gate (v94) | `FULL_MAJORANA_K3_ALE_VACUUM_FUNCTIONAL_GATE_v94.md` |
| 456 |  |  | The resolved negative-E6 cap-matching gate (v94) — REGISTRATION WR | `RESOLVED_E6_CAP_MATCHING_GATE_v94.md` |
| 455 |  | (c), structural matching obstruction: | The orbifold graviton–ghost cone gate (v94) — REGISTRATION WRITTEN | `ORBIFOLD_GRAVITON_GHOST_CONE_GATE_v94.md` |
| 454 |  |  | The orbifold Hartle–Hawking amplitude gate (v94) — REGISTRATION WR | `ORBIFOLD_HH_AMPLITUDE_GATE_v94.md` |
| 453 |  |  | The boundary counterterm census gate (v94) — REGISTRATION WRITTEN  | `BOUNDARY_COUNTERTERM_CENSUS_GATE_v94.md` |
| 453 |  | 2 fires with the failure isolated to a single constraint: C1, the  | Inverse solar identification gate (v94, script 470) | `INVERSE_SOLAR_IDENTIFICATION_GATE_v94.md` |
| 452 |  |  | The boundary torsion gate (v94) — REGISTRATION WRITTEN BEFORE EVAL | `BOUNDARY_TORSION_GATE_v94.md` |
| 451 |  |  | The wall-operator profile gate (v94) — REGISTRATION WRITTEN BEFORE | `WALL_OPERATOR_PROFILE_GATE_v94.md` |
| 450 |  | (b) — no upgrade | The density-weighted aggregate gate (v94) — DISCLOSED REGISTRATION | `DENSITY_WEIGHTED_AGGREGATE_GATE_v94.md` |
| 449 |  | adjudication (by the letter of §3): exit (c) — the full upgrade re | The connected cap-overlap quadrature gate (v94) — PRE-REGISTRATION | `CAP_OVERLAP_CONNECTED_GATE_v94.md` |
| 448 |  | (c) — mixed/tail-dominated; NO reclassification | The cap-overlap quadrature gate (v94) — PRE-REGISTRATION SECTION W | `CAP_OVERLAP_QUADRATURE_GATE_v94.md` |
| 447 |  |  | The cap-flux deck-breaking gate: the boundary supplies what the bu | `CAP_FLUX_DECK_BREAKING_GATE_v94.md` |
| 446 |  |  | The G6-P reinterpretation gate: the N_g = 12 identity retired as p | `G6P_REINTERPRETATION_GATE_v94.md` |
| 445 |  |  | The solar block-replacement gate: branch (ii) adjudicated — the so | `SOLAR_BLOCK_REPLACEMENT_GATE_v94.md` |
| 444 |  |  | The mixing-mass interface gate: the n-fork m₁₂² attack (v94) | `MIXING_MASS_INTERFACE_GATE_v94.md` |
| 443 |  |  | Closed-universe T* CMB transfer gate (v94) | `TSTAR_CMB_TRANSFER_GATE_v94.md` |
| 442 | STALE |  | APS/transmission domain-equivalence gate (v94) | `APS_TRANSMISSION_DOMAIN_EQUIVALENCE_GATE_v94.md` |
| 441 |  |  | Boundary-to-matter residue gate (v94) | `BOUNDARY_MATTER_RESIDUE_GATE_v94.md` |
| 439 |  |  | Exact global \(T^*\) scalar/CMB-kernel gate (v94) | `TSTAR_EXACT_GLOBAL_CMB_KERNEL_GATE_v94.md` |
| 438 |  |  | Local ADE family-operator transport gate (v94) | `LOCAL_ADE_FAMILY_OPERATOR_TRANSPORT_GATE_v94.md` |
| 438 |  |  | Physical Haar-state pushforward correspondence gate (v94) | `PHYSICAL_HAAR_PUSHFORWARD_CORRESPONDENCE_GATE_v94.md` |
| 438 |  |  | Spatial-realization forcing gate for the derived \(\mathbb Z_3\) | `Z3_SPATIAL_REALIZATION_FORCING_GATE_v94.md` |
| 436 |  |  | Scheme-independent topology-selector no-go | `SCHEME_INDEPENDENT_TOPOLOGY_SELECTOR_NO_GO_v94.md` |
| 434 |  |  | Large-scale topology transport gate (v94) | `LARGE_SCALE_TOPOLOGY_TRANSPORT_GATE_v94.md` |
| 430 |  |  | Vacuum selection, the electroweak hierarchy, and the cosmological  | `VACUUM_SELECTION_HIERARCHY_CC_GATE_v94.md` |
| 429 |  |  | The kappa_x interface gate: the metric-spectral interface quartic  | `KAPPA_X_INTERFACE_GATE_v94.md` |
| 428 |  |  | The two-sector Higgs gate: the n-fork explained by the mixture, th | `TWO_SECTOR_HIGGS_GATE_v94.md` |
| 427 |  |  | The one-knob merge gate: the 2026-06-29 note re-verified; the merg | `ONE_KNOB_MERGE_GATE_v94.md` |
| 426 |  |  | The G6-P gate: the one predicted gauge-coupling relation -- and it | `G6P_COUPLING_RELATION_GATE_v94.md` |
| 425 |  |  | The activation-F2 gate: the gravity lock excludes Scheme A -- the  | `ACTIVATION_F2_GATE_v94.md` |
| 423 |  |  | The quadratic-degeneracy gate: the universal boundary theorem, the | `QUADRATIC_DEGENERACY_GATE_v94.md` |
| 422 |  |  | The solar-flavour identification at the root: no relabeling escape | `SOLAR_IDENTIFICATION_GATE_v94.md` |
| 421 |  |  | The scheme-matching gate: spectral-action vs committed normalizati | `SCHEME_MATCHING_GATE_v94.md` |
| 418 |  |  | The gamma_hat evaluation gate: exact lepton-flatness closure (v94) | `GAMMA_HAT_EVALUATION_GATE_v94.md` |
| 417 |  |  | The ALE pushforward construction of gamma_hat (v94) | `ALE_PUSHFORWARD_GAMMA_HAT_GATE_v94.md` |
| 416 |  |  | The FI-ray polarization-datum gate: wall-limit closure (v94) | `FI_RAY_POLARIZATION_DATUM_GATE_v94.md` |
| 416 |  | 5 -- external physical package present but provenance unresolved | Global K3/ALE family selection and admission gate (v94) | `GLOBAL_K3_ALE_FAMILY_SELECTION_ADMISSION_GATE_v94.md` |
| 415 |  |  | The mediator existence gate: one invariant scalar, one threshold ( | `MEDIATOR_EXISTENCE_GATE_v94.md` |
| 415 |  |  | Tests of candidate new physical inputs for vacuum selection (v94) | `NEW_PHYSICAL_INPUT_OPTION_TESTS_v94.md` |
| 414 |  |  | The (S)-principle gate on the charged determinant-line orientation | `S_PRINCIPLE_ORIENTATION_BIT_GATE_v94.md` |
| 413 |  |  | Boundary derivation of the rank-one selector kappa_Delta (v94) | `BOUNDARY_KAPPA_DELTA_DERIVATION_GATE_v94.md` |
| 402 |  |  | Hom-line one-loop effective-potential gate (v94) | `HOM_LINE_ONE_LOOP_EFFECTIVE_POTENTIAL_GATE_v94.md` |
| 402 |  |  | Branch (iii) executed: the solar-flavour tension is a named open i | `SOLAR_TENSION_PROPAGATION_GATE_v94.md` |
| 401 |  |  | The committed nu textures on the exact-spectrum engine: forward wi | `COMMITTED_NU_TEXTURE_ENGINE_GATE_v94.md` |
| 400 |  |  | The H15/m_H closure gate: derived coefficients, the matching-norm  | `H15_PORTAL_CLOSURE_GATE_v94.md` |
| 400 |  |  | The m_H threshold ledger from the parameter-free PS leg (v94) | `MH_THRESHOLD_LEDGER_GATE_v94.md` |
| 400 |  |  | Exact root-divisor calculation for orbifold coercivity | `ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md` |
| 399 |  |  | The 2026-07-16 verification-ledger tail: adjudicated and closed (v | `LEDGER_TAIL_CLOSURE_GATE_v94.md` |
| 398 |  |  | The "45-sector Yukawa display" item, resolved by refutation: no su | `YUKAWA_45_DISPLAY_GATE_v94.md` |
| 397 |  |  | The Layer-B shifted-tower item, resolved: the identification is im | `LAYER_B_SHIFTED_TOWER_GATE_v94.md` |
| 396 |  |  | A9 executed: the cover-pushforward identification is a theorem — t | `COVER_PUSHFORWARD_IDENTIFICATION_GATE_v94.md` |
| 395 |  |  | A6 endpoint: the κ-commitment adjudication — the weld pins M_R, no | `KAPPA_COMMITMENT_ADJUDICATION_GATE_v94.md` |
| 394 |  |  | A6 rung 394: the proxy-free spectral sweep — the branch verdict sp | `PROXY_FREE_SPECTRAL_SWEEP_GATE_v94.md` |
| 393 |  |  | A6 re-scoped rung executed: the exact seesaw entries close the pro | `SEESAW_PINNED_MIXING_GATE_v94.md` |
| 392 | STALE |  | A6 ladder step 1 executed and ADJUDICATED: the d/e coupling does n | `SDP_MIXING_COUPLED_CHARGED_GATE_v94.md` |
| 391 |  |  | A6, SDP step: the mixing-sector relaxation pipeline — first nonvac | `SDP_MIXING_BOUND_GATE_v94.md` |
| 390 |  |  | A6 executed at the fix-#1 level: the trace-propagation certificate | `TRACE_PROPAGATED_BOUND_GATE_v94.md` |
| 389 |  |  | A7 closes: the precision layer resolves from a blanket bracket int | `A7_CLOSURE_GATE_v94.md` |
| 388 |  |  | A7 opening deliverable: the missing m_H script exists — and it loc | `HIGGS_RG_RETRODICTION_GATE_v94.md` |
| 387 |  |  | Family-sector input closure: the hypothesis becomes a scope-conseq | `FAMILY_INPUT_CLOSURE_GATE_v94.md` |
| 386 |  |  | The Cabibbo–reactor relation promoted to the right convention: str | `CABIBBO_REACTOR_PROMOTION_GATE_v94.md` |
| 385 |  |  | A2: the parity→Hermitian M_d check — the transpose fork dissolves, | `PARITY_HERMITIAN_MD_GATE_v94.md` |
| 384 |  |  | The consumer trace: family-twisted η has exactly three committed c | `TRIPLET_CONSUMER_TRACE_GATE_v94.md` |
| 383 |  |  | The triplet-twist η discriminator: Δη = 1 exactly — the family for | `TRIPLET_ETA_DISCRIMINATOR_GATE_v94.md` |
| 382 |  |  | The 3-dim-irrep fork: substrate certified, exclusion localised on  | `THREE_DIM_IRREP_SUBSTRATE_GATE_v94.md` |
| 381 |  |  | The SUSY scoping cluster is closed: A21/A24/B19 verified repaired  | `SUSY_SCOPING_VERIFY_GATE_v94.md` |
| 380 |  |  | Exact-rational recheck of the DeWitt/Killing gate: 378 confirmed,  | `DEWITT_KILLING_EXACT_RECHECK_GATE_v94.md` |
| 379 |  |  | prop:ghost-free and prop:inst-mb verified: the needs-computation s | `GHOSTFREE_INSTMB_VERIFY_GATE_v94.md` |
| 378 |  |  | DeWitt signature table and coset Killing norms: verified, one resi | `DEWITT_SIGNATURE_KILLING_GATE_v94.md` |
| 377 |  |  | Small-p and large-p Hosotani campaigns: independent recomputation  | `SMALLP_LARGEP_RECOMPUTE_GATE_v94.md` |
| 375 |  |  | The M_KK threshold route does not close the reactor-angle gap (v94 | `MKK_THRESHOLD_GATE_v94.md` |
| 374 |  |  | The non-abelian part of T* cannot supply the flavour structure (v9 | `NONABELIAN_TSTAR_FLAVOUR_GATE_v94.md` |
| 373 |  |  | The two theta_ell accounts reconciled: one structure, and the pape | `THETA_ELL_ACCOUNTS_RECONCILED_GATE_v94.md` |
| 372 | STALE |  | Flavour on the brane-separated structure: the mirror failure (v94) | `BRANE_SEPARATED_FLAVOUR_GATE_v94.md` |
| 371 |  |  | Reconciling the two flavour structures: one physical fork (v94) | `FLAVOUR_STRUCTURES_RECONCILED_GATE_v94.md` |
| 369 | RETRACTED |  | Gate 369 vs script 139: the maximal-mixing claim starts from posit | `SCRIPT139_DIRECT_COMPARISON_GATE_v94.md` |
| 369 |  |  | Forward test of maximal atmospheric mixing: the model predicts 0.1 | `THETA23_FORWARD_TEST_GATE_v94.md` |
| 368 |  |  | The paper's model, honestly tested: the obstruction is now lepton  | `PAPERS_MODEL_HONEST_FULL_GATE_v94.md` |
| 367 |  |  | Flavour on the paper's model: the neutrino obstruction was a regul | `PAPERS_MODEL_FLAVOUR_RETEST_GATE_v94.md` |
| 366 |  |  | Does thm:weld constrain the Majorana scale? Yes -- and the fitted  | `WELD_MAJORANA_AUDIT_GATE_v94.md` |
| 365 |  |  | The seesaw inverts: M_R is forced, and the obstruction is a scale  | `SEESAW_INVERSION_GATE_v94.md` |
| 364 | RETRACTED |  | Relaxing the T15 Clebsch: the two-spurion span is the last suspect | `CLEBSCH_RELAXATION_GATE_v94.md` |
| 363 |  |  | Relaxing the 2+1 Majorana texture: the texture was the wrong suspe | `MAJORANA_TEXTURE_RELAXATION_GATE_v94.md` |
| 362 |  |  | Joint fit seeded from both sector solutions: the neutrino spectrum | `JOINT_FIT_UNION_SEEDED_GATE_v94.md` |
| 361 |  |  | Certified global bound: attempt, outcome, and what it uncovered (v | `CERTIFIED_BOUND_ATTEMPT_GATE_v94.md` |
| 356 |  |  | Matched-effort re-audit of the flavour gates (v94) | `MATCHED_EFFORT_REAUDIT_GATE_v94.md` |
| 353 | STALE |  | Matched-effort control, and a retraction (v94) | `MATCHED_EFFORT_CONTROL_GATE_v94.md` |
| 353 | STALE |  | Seesaw completion with parameters declared up front (v94) | `SEESAW_COMPLETION_DECLARED_PARAMETERS_GATE_v94.md` |
| 347 | STALE |  | Renormalizable \(H_{15}\)/second-bidoublet completion gate (v94) | `RENORMALIZABLE_H15_SECOND_BIDOUBLET_GATE_v94.md` |
| 346 |  |  | One-added oriented-tensor flavour-fit gate (v94) | `ONE_ADDED_ORIENTED_TENSOR_FIT_GATE_v94.md` |
| 345 |  |  | Heavy Yukawa-threshold tensor gate (v94) | `HEAVY_YUKAWA_THRESHOLD_TENSOR_GATE_v94.md` |
| 344 |  |  | Finite (M_3) gauge-threshold gate (v94) | `M3_FINITE_GAUGE_THRESHOLD_GATE_v94.md` |
| 343 |  |  | Constrained boundary-value flavour fit gate (v94) | `CONSTRAINED_BOUNDARY_VALUE_FLAVOUR_FIT_GATE_v94.md` |
| 342 |  |  | Minimal matched \(M_3\) Pati--Salam action gate (v94) | `M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md` |
| 341 |  |  | Minimal boundary-EFT one-loop running gate (v94) | `MINIMAL_BOUNDARY_EFT_ONE_LOOP_RUNNING_GATE_v94.md` |
| 340 |  |  | Relative APS generation operator and no-cover gate (v94) | `RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md` |
| 339 |  |  | Physical Gate-6 boundary matching gate (v94) | `PHYSICAL_GATE6_BOUNDARY_MATCHING_GATE_v94.md` |
| 338 |  |  | Minimal boundary EFT, CP and predictivity gate (v94) | `MINIMAL_BOUNDARY_EFT_CP_PREDICTIVITY_GATE_v94.md` |
| 329 |  |  | Minimal boundary mediator correspondence gate (v94) | `BOUNDARY_MEDIATOR_CORRESPONDENCE_GATE_v94.md` |
| 328 |  |  | Centre/traceless composite-pole gate (v94) | `CENTRE_TRACELESS_COMPOSITE_POLE_GATE_v94.md` |
| 328 |  |  | Microscopic degree-two boundary-intertwiner classification gate (v | `MICROSCOPIC_DEGREE_TWO_INTERTWINER_CLASSIFICATION_GATE_v94.md` |
| 327 |  |  | Affine-\(E_6\) ALE-collapse and soft-coefficient gate (v94) | `AFFINE_E6_ALE_COLLAPSE_SOFT_COEFFICIENT_GATE_v94.md` |
| 327 |  |  | Affine-\(E_6\) unpaired constraint-normal determinant gate (v94) | `AFFINE_E6_UNPAIRED_NORMAL_DETERMINANT_GATE_v94.md` |
| 327 |  |  | Reflection-equivariant affine-$E_6$ instanton lifting gate (v94) | `REFLECTION_EQUIVARIANT_INSTANTON_LIFTING_GATE_v94.md` |
| 325 |  |  | (Y^{14}) period to affine-(E_6) FI-chamber gate (v94) | `Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md` |
| 324 |  |  | Two-channel Wilsonian threshold-matching gate (v94) | `TWO_CHANNEL_WILSONIAN_THRESHOLD_MATCHING_GATE_v94.md` |
| 323 |  |  | Affine-\(E_6\) two-channel FI wall-limit gate (v94) | `AFFINE_E6_TWO_CHANNEL_WALL_LIMIT_GATE_v94.md` |
| 322 |  |  | Affine-\(E_6\) equivariant purity representative and sign gate (v9 | `AFFINE_E6_EQUIVARIANT_PURITY_SIGN_GATE_v94.md` |
| 322 |  |  | Plucker--Segre purity and normal-bundle gate (v94) | `PLUCKER_SEGRE_PURITY_NORMAL_BUNDLE_GATE_v94.md` |
| 321 |  |  | Affine-\(E_6\) constraint-target two-tensor gate (v94) | `AFFINE_E6_CONSTRAINT_TARGET_TENSOR_GATE_v94.md` |
| 321 |  |  | Minimal Pati--Salam boundary/ALE correlator closure gate (v94) | `PS_BOUNDARY_ALE_CORRELATOR_CLOSURE_GATE_v94.md` |
| 318 |  |  | Relative boundary-to-finite correspondence gate | `RELATIVE_KK_GENERATION_CORRESPONDENCE_v94.md` |
| 317 |  |  | Regular-generation forcing in the \(Y^{14}\) metric-bundle program | `REGULAR_GENERATION_FORCING_NO_GO_v94.md` |
| 316 |  |  | Minimal affine-\(E_6\) sector-enlargement gate (v94) | `AFFINE_E6_MINIMAL_SECTOR_ENLARGEMENT_GATE_v94.md` |
| 316 |  |  | Affine-\(E_6\) quiver localization and physical-vertex gate | `AFFINE_E6_QUIVER_LOCALIZATION_GATE_v94.md` |
| 316 |  |  | Gauge-completed equivariant instanton gate | `GAUGE_COMPLETED_EQUIVARIANT_INSTANTON_GATE_v94.md` |
| 316 |  |  | Committed non-Gaussian centre/traceless (QQ)-kernel search gate (v | `NON_GAUSSIAN_QQ_KERNEL_SEARCH_GATE_v94.md` |
| 315 |  |  | Mixed instanton--boundary vertex gate | `MIXED_INSTANTON_BOUNDARY_VERTEX_GATE_v94.md` |
| 314 |  |  | Tangential pseudoscalar and Wilson-shift gate | `TANGENTIAL_PSEUDOSCALAR_WILSON_SHIFT_GATE_v94.md` |
| 312 |  |  | Four-species Dirac intertwiners and the oriented-deck closure gate | `FOUR_SPECIES_DIRAC_ORIENTED_DECK_GATE_v94.md` |
| 311 |  |  | Basis-compatible audit of the cubic-root CKM/PMNS factorization | `Z3_CKM_PMNS_BASIS_COMPATIBLE_AUDIT_v94.md` |
| 310 | STALE |  | Microscopic matching of the boundary generation field | `BOUNDARY_EFT_MICROSCOPIC_MATCHING_NO_GO_v94.md` |
| 309 |  |  | Derivation of the pointed boundary-EFT generation field | `BOUNDARY_EFT_GENERATION_FIELD_DERIVATION_v94.md` |
| 308 |  |  | Cubic-vertex and charged-profile existence gate | `CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md` |
| 307 |  |  | Matched boundary/ALE zero-order functional gate | `MATCHED_BOUNDARY_ALE_ZERO_ORDER_FUNCTIONAL_GATE_v94.md` |
| 306 |  |  | Pointed-McKay completion of the Majorana bridge direction | `POINTED_MCKAY_MAJORANA_BRIDGE_COMPLETION_v94.md` |
| 305 |  |  | The (A_4;3_s) Majorana bridge: common-channel no-go and completion | `A4_MAJORANA_BRIDGE_NO_GO_v94.md` |
| 304 |  |  | Boundary/ALE charged flavour-selector gate | `BOUNDARY_ALE_FLAVOUR_SELECTOR_v94.md` |
| 303 |  |  | Regular-generation coefficient triple and gauge-cost gate | `REGULAR_GENERATION_COEFFICIENT_TRIPLE_v94.md` |
| 302 |  |  | The full \(Y^{14}\) tangential Majorana-crossing gate | `Y14_FULL_TANGENTIAL_MAJORANA_CROSSING_GATE_v94.md` |
| 301 |  |  | Majorana activation gate for the canonical \(Y^{14}\) orbit | `Y14_MAJORANA_ACTIVATION_GATE_v94.md` |
| 298 |  |  | Canonical recovery of the Standard Model algebra from the \(Y^{14} | `Y14_CANONICAL_SM_ALGEBRA_THREE_GATE_v94.md` |
| 295 |  |  | The transferred Pati--Salam scalar potential on the \(Y^{14}\) fin | `Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md` |
| 294 |  |  | Full parent Pati--Salam spectral equivalence | `PARENT_PATI_SALAM_SPECTRAL_EQUIVALENCE_v94.md` |
| 293 |  |  | Majorana vacuum and the beyond-first-order Pati--Salam bridge | `MAJORANA_VACUUM_BREAKING_BRIDGE_v94.md` |
| 292 |  |  | Product triple and spectral-action equivalence | `PRODUCT_SPECTRAL_ACTION_EQUIVALENCE_v94.md` |
| 291 |  |  | Three-generation finite-triple extension | `THREE_GENERATION_FINITE_TRIPLE_GATE_v94.md` |
| 290 |  |  | Finite one-forms and the status of non-Wilson breaking | `FINITE_ONE_FORM_BREAKING_GATE_v94.md` |
| 289 |  |  | Finite Poincare and orientability audit | `FINITE_POINCARE_ORIENTABILITY_GATE_v94.md` |
| 288 |  |  | Dimension and signature rigidity gate | `DIMENSION_SIGNATURE_RIGIDITY_GATE_v94.md` |
| 287 |  |  | Finite KO-6 spectral-triple kinematics from the \(Y^{14}\) spin mo | `FINITE_KO6_TRIPLE_KINEMATICS_v94.md` |
| 286 |  |  | Intrinsic Majorana-line gate | `INTRINSIC_MAJORANA_LINE_GATE_v94.md` |
| 285 |  |  | Intrinsic-forcing gate for the order-three Wilson reduction | `WILSON_INTRINSIC_FORCING_GATE_v94.md` |
| 284 |  |  | Canonical Cartan--Clifford origin of the Pati--Salam finite algebr | `CANONICAL_CARTAN_CLIFFORD_ALGEBRA_v94.md` |
| 283 |  |  | Recovery of the Standard Model spectral algebra | `SM_SPECTRAL_ALGEBRA_RECOVERY_v94.md` |
| 282 |  |  | Enlarged Pati--Salam carrier branching gate (SC282) | `ENLARGED_KPS_CARRIER_BRANCHING_GATE_v94.md` |
| 281 |  |  | Unreduced Cartan--Lichnerowicz decision theorem (SC281) | `UNREDUCED_CARTAN_LICHNEROWICZ_DECISION_v94.md` |
| 280 |  |  | Full-carrier geometric weak action (SC280) | `FULL_CARRIER_WEAK_ACTION_THEOREM_v94.md` |
| 279 |  |  | Absolute normalization of the forced \(D_2\) carrier (SC279) | `D2_ABSOLUTE_PLANCHEREL_NORMALIZATION_v94.md` |
| 278 |  |  | The forced \(D_2\) Plancherel measure (SC278) | `D2_PLANCHEREL_MEASURE_THEOREM_v94.md` |
| 277 |  |  | Full (S_9) Plancherel-carrier inventory (SC277) | `FULL_S9_PLANCHEREL_CARRIER_INVENTORY_v94.md` |
| 276 |  |  | (S_9) Poisson/intertwiner descent theorem (SC276) | `S9_POISSON_INTERTWINER_DESCENT_THEOREM_v94.md` |
| 275 |  |  | Vector-Plancherel weak-generator calculation (SC275) | `VECTOR_PLANCHEREL_WEAK_GENERATOR_CALCULATION_v94.md` |
| 274 |  |  | Dynamical Plancherel-density derivation gate (SC274) | `DYNAMICAL_PLANCHEREL_DENSITY_DERIVATION_GATE_v94.md` |
| 273 |  |  | Fixed compensating modular-connection theorem (SC273) | `COMPENSATING_MODULAR_CONNECTION_NO_GO_v94.md` |
| 272 |  |  | Canonical modular-generator attack (SC272) | `CANONICAL_MODULAR_GENERATOR_ATTACK_v94.md` |
| 271 |  |  | Derived modular standard form and continuous-core gate (SC271) | `MODULAR_STANDARD_FORM_CORE_GATE_v94.md` |
| 270 |  |  | Fixed-domain physical spectral-action gate (SC270) | `FIXED_DOMAIN_SPECTRAL_ACTION_GATE_v94.md` |
| 269 |  |  | Internal compact-Clifford algebra classification (SC269) | `INTERNAL_COMPACT_CLIFFORD_ALGEBRA_v94.md` |
| 268 |  |  | Cartan--Plancherel spectral-module theorem (SC268) | `CARTAN_PLANCHEREL_SPECTRAL_MODULE_v94.md` |
| 267 |  |  | Spectral connection redirect (SC267) | `SPECTRAL_CONNECTION_REDIRECT_v94.md` |
| 265 |  |  | Canonical connection derivation gate (SC265) | `CANONICAL_CONNECTION_DERIVATION_v94.md` |
| 264 |  |  | Gate 6 final adjudication (SC264) | `GATE6_FINAL_ADJUDICATION_v94.md` |
| 263 |  |  | Gate 6 Pati--Salam matching recovery (SC263) | `GATE6_PS_MATCHING_RECOVERY_v94.md` |
| 262 |  |  | Gate-6 recovery II: healthy compact-vector KK quartic (SC262) | `GATE6_HEALTHY_KK_QUARTIC_v94.md` |
| 261 |  |  | Gate-6 recovery I: constrained trace and corrected quartic target  | `GATE6_TRACE_CONSTRAINT_RECOVERY_v94.md` |
| 260 | STALE |  | Matching and decoupling gate (SC260) | `MATCHING_DECOUPLING_GATE_v94.md` |
| 259 |  |  | Physical unitarity gate (SC259) | `PHYSICAL_UNITARITY_GATE_v94.md` |
| 258 |  |  | Affine-\(E_6\) reflection-equivariant BRST and soft-supertrace gat | `AFFINE_E6_REFLECTION_BRST_SUPERTRACE_GATE_v94.md` |
| 257 |  |  | Quantum BRST and global anomaly gate (SC257) | `QUANTUM_ANOMALY_GATE_v94.md` |
| 256 |  |  | Local causal renormalization gate (SC256) | `LOCAL_CAUSAL_RENORMALIZATION_GATE_v94.md` |
| 255 | STALE |  | Lorentzian domains and Hadamard gate (SC255) | `LORENTZIAN_DOMAIN_HADAMARD_GATE_v94.md` |
| 254 |  |  | Classical BV closure gate for the relative-vacuum EFT (SC254) | `CLASSICAL_BV_CLOSURE_GATE_v94.md` |
| 253 |  |  | Selection of the physical Lorentzian theory: relative-vacuum EFT ( | `RELATIVE_VACUUM_LORENTZIAN_EFT_SELECTION_v94.md` |
| 252 |  |  | Compact-quotient forcedness gate (SC252) | `COMPACT_QUOTIENT_FORCEDNESS_v94.md` |
| 251 |  |  | Modular BV/BRST all-orders selection test | `MODULAR_BRST_ALL_ORDERS_SELECTION_v94.md` |
| 250 |  |  | Physical-generator algebra dichotomy | `PHYSICAL_GENERATOR_ALGEBRA_DICHOTOMY_v94.md` |
| 249 |  |  | The spinor-bundle base Seeley–DeWitt assembly: c(R²) audit — SC249 | `SPINOR_A4_STAROBINSKY_ASSEMBLY_v94.md` |
| 248 |  |  | Morse-trace gap-reading adjudication — SC248 | `MORSE_GAP_READING_ADJUDICATION_v94.md` |
| 247 |  |  | Operator-level ESA + Feynman resolvent for the actual vacuum bundl | `SEVEN_SEVEN_ACTUAL_OPERATOR_ESA_FEYNMAN_v94.md` |
| 246 | STALE |  | The interacting four-channel quartic assembly — SC246 | `SEVEN_SEVEN_INTERACTING_QUARTIC_ASSEMBLY_v94.md` |
| 245 |  |  | SC245 — The orientation bit is not in the causal measure: exhausti | `SEVEN_SEVEN_CAUSAL_ORIENTATION_EXHAUSTION_v94.md` |
| 244 |  |  | SC244 — KMS/statistics rigidity of the orientation on the compact  | `SEVEN_SEVEN_MODULAR_KMS_ORIENTATION_v94.md` |
| 243 |  |  | Boundary groupoid / spectral-faithfulness attack on `A_reg` | `BOUNDARY_GROUPOID_SPECTRAL_ATTACK_v94.md` |
| 242 |  |  | Can the physical fermion bundle be forced to be the regular pushfo | `REGULAR_PUSHFORWARD_RESEARCH_v94.md` |
| 241 |  |  | Is the three-character APS family physically compulsory? | `APS_THREE_CHARACTER_COMPULSION_v94.md` |
| 240 |  |  | I3 realistic win: boundary-character gluing without identifying th | `I3_BOUNDARY_CHARACTER_GLUE_v94.md` |
| 240 |  |  | I3 dependency audit and determinant-line propagation | `I3_DEPENDENCY_AUDIT_v94.md` |
| 239 |  |  | SC239 — Moment reduction and local cancellation of the modular ano | `SEVEN_SEVEN_MODULAR_ANOMALY_COUNTERTERM_v94.md` |
| 238 |  |  | SC238 — Wall-finiteness audit of the measure-weighted modular obje | `SEVEN_SEVEN_MODULAR_WALL_FINITENESS_v94.md` |
| 237 |  |  | TOPOLOGICAL_SELECTION_QUOTIENT_HESSIAN_v94 | `TOPOLOGICAL_SELECTION_QUOTIENT_HESSIAN_v94.md` |
| 236 |  |  | SC236 — Canonical modular-weight compatibility test | `SEVEN_SEVEN_MODULAR_WEIGHT_COMPATIBILITY_v94.md` |
| 235 |  |  | SC235 — Nonlinear closure of the trace-compatible Weyl subsector | `SEVEN_SEVEN_NONLINEAR_WEYL_SUBSECTOR_v94.md` |
| 234 |  |  | SC234 — Actual non-decaying kernel and relative-ideal obstruction | `SEVEN_SEVEN_ACTUAL_KERNEL_RELATIVE_IDEAL_v94.md` |
| 233 |  |  | De-anchoring the statistics orientation: the stability dichotomy | `TOPOLOGICAL_SELECTION_ORIENTATION_DEANCHOR_v94.md` |
| 232 |  |  | Deriving r — and dissolving it: parameter-free SM selection on S³/ | `TOPOLOGICAL_SELECTION_R_DERIVATION_v94.md` |
| 231 | STALE |  | The colour bootstrap: SU(3), E₆, Z₃, S³/T* as the unique fixed poi | `TOPOLOGICAL_SELECTION_COLOUR_BOOTSTRAP_v94.md` |
| 230 |  |  | n_gen = 3 derived internally: transparency universality + the inte | `TOPOLOGICAL_SELECTION_NGEN_INTERNAL_v94.md` |
| 229 |  |  | SC229 — Knapp–Stein affiliation test and absolute-trace obstructio | `SEVEN_SEVEN_KNAPP_STEIN_AFFILIATION_OBSTRUCTION_v94.md` |
| 228 |  |  | SC228 — M-character transition graph and minimal channel algebra | `SEVEN_SEVEN_M_CHARACTER_TRANSITION_GRAPH_v94.md` |
| 227 | STALE |  | SC227 — Physical four-channel spinor Plancherel moments | `SEVEN_SEVEN_PHYSICAL_SPINOR_MOMENTS_v94.md` |
| 226 |  |  | SC226 — Spinor (K)-type Plancherel lift on (SL(4,mathbb R)/SO(4)) | `SEVEN_SEVEN_SPINOR_KTYPE_PLANCHEREL_LIFT_v94.md` |
| 225 |  |  | Semifinite Plancherel realization and APS promotion criterion | `SEVEN_SEVEN_SEMIFINITE_PLANCHEREL_PROMOTION_v94.md` |
| 224 |  |  | Plancherel continuum and the compact-resolvent obstruction | `SEVEN_SEVEN_PLANCHEREL_RESOLVENT_OBSTRUCTION_v94.md` |
| 223 |  |  | Post-GHP charge conjugation and complete collar naturality | `SEVEN_SEVEN_POST_GHP_COLLAR_CONJUGATION_v94.md` |
| 222 |  |  | Complete DtN-symbol conjugation audit | `SEVEN_SEVEN_DTN_SYMBOL_AUDIT_v94.md` |
| 221 |  |  | Topological selection revisited: internal admissibility, v+c fusio | `TOPOLOGICAL_SELECTION_INTERNAL_ADMISSIBILITY_v94.md` |
| 220 |  |  | Lower-order Dirichlet-to-Neumann mismatch after conjugate pairing | `SEVEN_SEVEN_DTN_MISMATCH_v94.md` |
| 219 |  |  | Full normal-tower correction for one APS boundary-mode flip | `SEVEN_SEVEN_COLLAR_DETERMINANT_CORRECTION_v94.md` |
| 218 |  |  | Pathwise spectral-section calculation for the transported Wick rou | `SEVEN_SEVEN_PATHWISE_SPECTRAL_SECTION_v94.md` |
| 217 |  |  | APS-domain trivialization for the transported Wick promotion | `SEVEN_SEVEN_APS_DOMAIN_TRIVIALIZATION_v94.md` |
| 216 | STALE |  | Transported Wick functional calculus: compact-resolvent branch | `SEVEN_SEVEN_TRANSPORTED_WICK_CONSTRUCTION_v94.md` |
| 215 |  |  | Positive-symmetrizer test for the off-vacuum (7,7) family | `SEVEN_SEVEN_SYMMETRIZER_OBSTRUCTION_v94.md` |
| 214 |  |  | Off-vacuum Feynman-cut obstruction and the corrected continuation  | `SEVEN_SEVEN_OFFVACUUM_FEYNMAN_OBSTRUCTION_v94.md` |
| 213 | STALE |  | Ultrastatic Feynman operator theorem: compact-resolvent branch | `SEVEN_SEVEN_ULTRASTATIC_FEYNMAN_OPERATOR_PROOF_v94.md` |
| 210 |  |  | Full versus relative spectral counting in the v94 `(7,7)` programm | `SEVEN_SEVEN_FULL_RELATIVE_COUNTING_PROOF_v94.md` |
| 171 |  |  | Unified Galois-Z2 / parity-odd no-go for theta_u and GJ-9 | `GALOIS_PARITY_SELECTOR_NOGO_v94.md` |
| 155 |  |  | Frontier Phase 2b (force attempt) — the Z₃-centre identification i | `FRONTIER_AVENUE_B_phase2b_nogo_v94.md` |
| 154 |  |  | Frontier Phase 2 (Avenue B) — matter-consistency: a partial forcin | `FRONTIER_AVENUE_B_matter_consistency_v94.md` |
| 153 |  |  | Frontier Phase 1 — Avenue A: the bubble as the shared construction | `FRONTIER_AVENUE_A_bubble_bridge_v94.md` |
| 152 |  |  | The compact spin^c index completion: existence is a theorem, not a | `COMPLETION_EXISTENCE_DERIVATION_v94.md` |
| 151 |  |  | The "imported compact K3 spin^c index theorem" — decomposition and | `K3_INDEX_IMPORT_REDUCTION_v94.md` |
| 148 | STALE |  | Input 3 — colour `A₂⊂E₈`: derivation attempt and clean certificati | `INPUT3_COLOUR_E8_LOCUS_v94.md` |
| 110 |  |  | Do topology, the determinant branch, and the CC force each other? | `COUPLING_ANALYSIS_topology_determinant_cc.md` |
| 105 |  |  | Relative ζ-determinant rigour (A2, deeper half — the D1–D5 analyti | `RELATIVE_DET_RIGOUR_SUMMARY.md` |
| 103 |  |  | (7,7)→(13,1) bridge at the vacuum — the operator-level link WP-1 w | `SEVEN_SEVEN_BRIDGE_SUMMARY.md` |
| 100 | SUPERSEDED |  | E8-enhancement selection — attack outcome | `E8_SELECTION_ATTACK_SUMMARY.md` |
| 97 |  |  | WP-3/4 — gauge sector (compact reduction + Yang–Mills emergence) | `WP34_GAUGE_SECTOR_SUMMARY.md` |
| 96 |  |  | WP-5 — A2-embedding classification (Lemma B closed; Lemma A sharpe | `WP5_A2_CLASSIFICATION_SUMMARY.md` |
| 91 |  |  | WP-2 — K3 three-generation theorem: verification scripts 91 & 92 | `WP2_THREE_GENERATION_SUMMARY.md` |
| 88 | STALE |  | WP-1 — Krein/Pontryagin regularised trace on the compactified (13, | `WP1_KREIN_TRACE_SUMMARY.md` |
| 77 |  |  | Memo: Can the Anchored CKM/PMNS Magnitudes and the EW-Hierarchy Tu | `FLAVOUR_HIERARCHY_DERIVABILITY_v94.md` |
| 32 |  |  | Research brief — the gravitational-instanton zero-mode overlap (fo | `GRAVITATIONAL_INSTANTON_BRIEF.md` |

## No gate number found

- `ANOMALY_TOWER_INFLATION_GATES_v94.md`
- `BOUNDARY_DEFORMED_PARENT_VACUUM_GATE_v94.md`
- `BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md`
- `CANONICAL_ORBIFOLD_COMPRESSION_GATE_v94.md`
- `CC_SPECULATIVE_MECHANISMS_REPORT.md`
- `CONFORMAL_NEGATIVE_INDEX_PROBLEM_v94.md`
- `CONTINUOUS_SECTOR_PARTITION_v94.md`
- `DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md`
- `EXPLICIT_K3_RANK3_PHYSICAL_FAMILY_SEED_GATE_v94.md`
- `FIXED_WEIERSTRASS_MARKED_PERIOD_COMPARISON_GATE_v94.md`
- `GRAVITATIONAL_INSTANTON_OVERLAP_v94.md`
- `GRAVITY_RENORM_AVENUES_v94.md`
- `HIGGS_IDENTITY_ANALYSIS_v94.md`
- `INDEFINITE_TRACE_PROBLEM_v94.md`
- `INFLATION_REVIVAL_GATE_v94.md`
- `INFLATON_CENSUS_GATE_v94.md`
- `LAMBDA_DET_AUDIT_SUMMARY.md`
- `MATCHED_PHYSICAL_FAMILY_SELECTOR_COEFFICIENT_GATE_v94.md`
- `M_EFF_DERIVATION_GATE_v94.md`
- `ORBIFOLD_COERCIVITY_AND_TAME_RESOLUTION_GATE_v94.md`
- `RESIDUAL_UP_A4_CELL_PROBE.md`
- `RESIDUAL_UP_CKM_CONTINUATION_v94.md`
- `SELECTED_SPATIAL_OPERATOR_PACKAGE_SCHEMA_v94.md`
- `SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md`
- `SEVEN_SEVEN_NONPERTURBATIVE_ROADMAP_v94.md`
- `SEVEN_SEVEN_WP77B_Q1_Q0_DERIVATION.md`
- `SPECTRAL_TRIPLET_THREE_GATE_CLOSURE_v94.md`
- `STRONG_CP_DENOTE_v94.md`
- `UP_INVERSE_A4_CELL_CLOSURE_ATTEMPT.md`
- `UP_INVERSE_PROJECTOR_SCAN_NO_GO.md`
- `VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md`
- `outreach_van_suijlekom.md`
- `y14_session_ledger.md`
