"""Make NOTES/protocol_draft_v3.txt: a copy of SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md (the author's
header) with the author's decisions on referee round 1 (NOTES/referee_r1.txt, findings 1-18) written in.
Targeted replacements in secs. 0-1 (each must match exactly once); secs. 2-7 are rewritten as a block."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib

SR = pathlib.Path(str(_REPO / "code"))
SRC = SR / 'RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md'
DST = SR / "studies/test_bau_l_2026-09-30/protocol_draft_v3.txt"
MARK = '(Results follow below; nothing above this line was edited after the run.)'

s = SRC.read_text(encoding='ascii')
assert '\r' not in s
REPL = []


def R(old, new):
    REPL.append((old, new))


# ------------------------------------------------------------------------------------------------------------ header
R("""re-derived the brief independently (NOTES/derivations.txt: the sign agrees; two corrections and the parameter count of
sec. 1.7 are taken from it) and built the scripts (NOTES/build_report.txt, with the author's decisions on its issues in
secs. 3 and 8). Everything above the marker line is frozen at the freeze; results are appended below it, verdict first,
deviations recorded there. SR = spectral_route_2026-09/, NOTES = SR/notes/test_bau_l_2026-09-30/.*""",
  """re-derived the brief independently (NOTES/derivations.txt: the sign agrees for the X-parity P; two corrections and the
parameter count of sec. 1.7 are taken from it) and built the scripts (NOTES/build_report.txt, with the author's decisions
on its issues in secs. 3 and 8). An independent referee (NOTES/referee_r1.txt, round 1: READY AFTER FIXES) showed that
the sign rests on two discrete properties of the parity, of which the construction fixes one (the fermions') and not the
other (the precursors'). The author's decisions on its findings are written in (build report sec. 9): the two X-parity
declarations are co-decisive cards (secs. 1.1-1.2), option 1's triplet content is card V6-L's (sec. 1.3), and two
sub-scans and new reports cover the ceiling (secs. 2-3). Everything above the marker line is frozen at the freeze;
results are appended below it, verdict first, deviations recorded there. SR = spectral_route_2026-09/,
NOTES = SR/notes/test_bau_l_2026-09-30/.*""")

# ------------------------------------------------------------------------------------------------------------ 0.1
R("""- **Question.** Can the texture T0 make the baryon asymmetry in the doublet content, under Test BAU's two declared
  histories?""",
  """- **Question.** Can the texture T0 make the baryon asymmetry in the doublet content, under Test BAU's two declared
  histories, and under which of the two X-parity declarations?""")

R("""- **Declared minimal doublet content** (card L-II): the dimension-five Majorana operators c (F^c X_R)(F^c X_R) and their
  P image; no mixed operator (F X_L^*)(F^c X_R) (c_M = 0); no complex dimension-five scalar operator linear in X_L; the
  heavy X_L doublet (mass m_chi ~ w_d) heavier than every non-tail producing state. The first two absences are the cone's
  Z2^L x Z2^R (X_L -> -X_L, X_R -> -X_R), broken softly by mu_Phi (S2 sec. D1); option 1's content has no such symmetry.
- **Complex vt.** A complex vt (arg vt != pi, from complex dimension-five scalar operators linear in X_L, sec. 1.3) is
  covered only by the reported variant V6-L (sec. 2), never by the decisive card.
- **Scope.** A FAIL does not cover: c_M != 0 (for example a singlet-fermion completion, sec. 1.7); a complex vt (V6-L
  reports it; a spontaneous bidoublet phase would also violate theta-bar = 0); y_t^PS(m_R) > sqrt(4 pi) (the decisive
  ceiling, sec. 1.4); a light X_L doublet; the other sign classes of M_u; non-thermal N production; histories other than
  H1 and H2.""",
  """- **Declared minimal doublet content** (option 2's, the cone content; cards L-II and L-II+): the dimension-five
  Majorana operators c (F^c X_R)(F^c X_R) and their P image; no mixed operator (F X_L^*)(F^c X_R) (c_M = 0); no complex
  dimension-five scalar operator linear in X_L; no (1,1,3) or (1,3,1) scalar (or else their coupling kappa_T to X_L, X_R
  and Phi set to zero, sec. 1.3); the heavy X_L doublet (mass m_chi ~ w_d) heavier than every non-tail producing state.
  The first two absences are the cone's Z2^L x Z2^R (X_L -> -X_L, X_R -> -X_R), broken softly by mu_Phi (S2 sec. D1),
  and the cone has no triplets; option 1's content (Test M's, with Test LR's (1,1,3) and (1,3,1)) has neither property.
- **The X-parity: two co-decisive declarations** (secs. 1.1-1.2; referee r1 finding 1). The sign of the doublet type II
  rests on two discrete properties of the P-type parity: P^2 on the fermions and P^2 on the precursors X. The
  construction fixes the first (its Majorana-Weyl Pin lift has P^2 = -1, sec. 1.1, control C1 (d)). It does not fix the
  second: the cone content is exactly Z2^L-symmetric, so P and P o Z2^L are both P-type parities of everything the
  construction fixes. Two declarations are therefore co-decisive:
  - card L-II: the X-parity P (P^2 = +1 on X; mu_Phi real in the canonical convention): vt < 0;
  - card L-II+: the X-parity P o Z2^L (P^2 = -1 on X; mu_Phi imaginary in the canonical convention): vt > 0.
  The doublet-content label is the better of the two, with the parity that gives it recorded; both labels are printed
  (sec. 3).
- **Complex vt.** A complex vt (arg vt away from pi and 0) comes from complex dimension-five scalar operators linear in
  X_L (sec. 1.3) and, in option 1's content with Test M's triplets, from a renormalisable coupling: there vt is
  generically complex with an O(1) phase (sec. 1.3; referee r1 finding 2). It is covered by card V6-L, labelled and
  printed as "option 1 (Test M content)" (sec. 2); its label does not enter the doublet-content label. L-II and L-II+
  cover option 1 only with kappa_T = 0 declared.
- **Scope.** A FAIL of the doublet content (neither L-II nor L-II+ PASS) does not cover: c_M != 0 (for example a
  singlet-fermion completion, sec. 1.7); a complex vt, including option 1's triplet content with kappa_T != 0 (V6-L
  reports it; a spontaneous bidoublet phase would also violate theta-bar = 0); y_t^PS(m_R) > sqrt(4 pi) (the decisive
  ceiling, sec. 1.4); a light X_L doublet; the other sign classes of M_u; non-thermal N production; histories other than
  H1 and H2. A FAIL of L-II alone does not cover the X-parity P o Z2^L (card L-II+), and a FAIL of L-II+ alone does not
  cover the X-parity P (card L-II).""")

# ------------------------------------------------------------------------------------------------------------ 0.2
R("""- **Sign.** In Test BAU's convention the doublet type II is vt = -w_BAU (w_L/w_d)^2 = -w_L^2/(2 w_BAU). The induced vev is
  P-aligned, so vt < 0 at every point, in every phase convention (sec. 1.2-1.3). In every Takagi direction the doublet
  type II opposes the type-I term: Test BAU's cancellation measure is Delta >= 1 everywhere.""",
  """- **Sign.** For P-aligned vevs and S_u = +1, in Test BAU's convention the doublet type II obeys the sign rule
  vt = (P^2 on fermions) x (P^2 on X) x w_BAU |w_L/w_d|^2, with |vt| = |w_L|^2/(2 w_BAU) (secs. 1.2-1.3). The
  construction's P^2 = -1 on fermions gives vt = -w_L^2/(2 w_BAU) < 0 at every point under the X-parity P (card L-II)
  and vt = +|w_L|^2/(2 w_BAU) > 0 at every point under P o Z2^L (card L-II+). The phase convention beta, the rephasings,
  the flavour rotations and complex conjugation do not change vt; the two X-parities are physically distinct (sec. 1.2).
- **Cancellation (vt < 0).** In every Takagi direction the doublet type II of L-II opposes the type-I term: Test BAU's
  cancellation measure is Delta = sqrt(1 + 4|vt|/(w_BAU sigma_1^2)) > 1 at every point, on every branch, so a point is
  TUNED (Delta > 10) iff |vt| > 24.75 w_BAU sigma_1^2 (sec. 1.2). Under L-II+ the two terms add (Delta = 1).""")

R("""- So the decisive card is Test BAU's T0-P(real) restricted to vt < 0 and |vt| <= vt_ceil, with f = 1 (card L-II,
  sec. 2).""",
  """- So the doublet content is decided by two co-decisive cards: Test BAU's T0-P(real) with f = 1 restricted to vt < 0
  and |vt| <= vt_ceil (L-II, whose label is taken over the union with its untuned sub-scan L-II-U), or to vt > 0 and
  |vt| <= min(vt_ceil, w_BAU sigma_1^2/4) (L-II+) (sec. 2).""")

# ------------------------------------------------------------------------------------------------------------ 0.3
R("""  author computed vt_EW ~ 2.57e-10 GeV before the freeze, and so knows that some recorded class-2 points lie inside the EW
  edge (with sin^2 theta >= 0.74) and that the H1 passes have the wrong sign for the doublet content. Test BAU-S run 1:
  every P_F strict pass has vt > 0.
- The builder read the same records (the results sections of Test BAU and Test BAU-S).""",
  """  author computed vt_EW ~ 2.57e-10 GeV before the freeze, and so knows that some recorded class-2 points lie inside the EW
  edge (with sin^2 theta >= 0.74) and that the H1 passes have the wrong sign for L-II (the X-parity P). Test BAU-S
  run 1: every P_F strict pass has vt > 0.
- L-II+ (co-decisive since referee round 1) is Test BAU's vt > 0 half of T0-P(real) with f = 1, new seeds and the
  ceiling min(vt_ceil, w_BAU sigma_1^2/4). The author knows its recorded counterpart: Test BAU's vt > 0 strict passes
  (7 in H1, 17 in H2, with the M_Delta band vertex) and Test BAU-S's P_F passes (all vt > 0); its prior (sec. 5)
  reflects this.
- The builder read the same records (the results sections of Test BAU and Test BAU-S).""")

R("""- **Size.** |vt| = w_L^2/(2 w_BAU) and sin^2 theta = w_L^2/v^2 = |vt|/vt_EW, the X_L share of the light Higgs, with""",
  """- **Size.** |vt| = |w_L|^2/(2 w_BAU) and sin^2 theta = |w_L|^2/v^2 = |vt|/vt_EW, the X_L share of the light Higgs, with""")

R("""### 1.8 Derivation-stage checks (NOTES/deriv_checks.py, runs 1-2; synthetic inputs only)""",
  """### 1.8 Derivation-stage checks (NOTES/deriv_checks.py runs 1-2, control C1 (d), referee scratch; no T0 input)""")

R("""  Delta > 10 at 66 % of synthetic vt < 0 branch points. The priors of sec. 5 were revised before the freeze because of
  the latter.
- Not computed before the freeze for any T0 input (T0's Dirac masses with V_CKM): any asymmetry, efficiency, R value or
  reconstruction under the doublet rules of card L-II or its variants; card F-L (run with the run); the classification
  of the recorded vt < 0 strict passes against vt_EW or vt_ceil.""",
  """  Delta > 10 at 66 % of synthetic vt < 0 branch points. The priors of sec. 5 were revised before the freeze because of
  the latter. The author chose the ceiling y_t^PS(m_R) <= sqrt(4 pi) (build report I-13 (b)) over y_t^PS(m_R) <= 1
  (option (c)) knowing that the recorded class-2 passes start at sin^2 theta = 0.74 (y_t^PS = 0.90), so that (c) would
  have kept at most the lowest of them (referee r1 finding 9 (b)).
- Dry run 4 (draft v3 code, synthetic texture) showed the same drive to the edge in the untuned sub-scan L-II-U: its
  accepted points reach its edge, Delta = 10 (1 - 5e-9), and its strict passes have Delta up to that edge (the TUNED
  boundary, as the tail boundary was in Test BAU's run 1). The Delta range of the strict passes is reported (sec. 3).
- The synthetic dry runs of drafts v1 and v2 (NOTES/dry/baul_run_run1.json to baul_run_run3.json, and one row of
  baul_run_run3_output.txt, "recorded -5.0000e-10") wrote the recorded vt of card F-L's seven rows. With Test BAU's JSON,
  F-L's counts inside the EW edge and inside the L-II domain could therefore be read off before the freeze; only its
  f = 1 R values and pass flags were unknown (referee r1 finding 9 (a)). These counts are declared not blind. From draft
  v3 on the synthetic card F-L does not write the recorded vt (dry run 4).
- Not computed before the freeze for any T0 input (T0's Dirac masses with V_CKM): any asymmetry, efficiency, R value or
  reconstruction under the doublet rules of cards L-II, L-II+ or their variants and sub-scans; card F-L (run with the
  run); the classification of the recorded vt < 0 strict passes against vt_EW or vt_ceil (not computed, but readable
  from the dry-run records, see above).""")

R("""| scratchpad smoke_c12.py, smoke_c345.py (not in the repository) | console | development tests of controls C1-C5: synthetic inputs; C4 re-evaluates recorded Test BAU run-1 points with the M_Delta band and chart restored (reproduces recorded numbers) |
| scratchpad probe_9x9.py, probe_prec.py | console | synthetic probes of the singlet completion and of the reconstruction residual floor |
| scratchpad smoke_v2.py | console | development test after the author's decisions: the new ceiling, V6-L's chart and C2 (synthetic) |
| SR/scripts/baul_controls.py (BAUL_DRY=1) | NOTES/dry/baul_controls_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code) | dry runs of the controls (C4 as above; everything else synthetic) |
| SR/scripts/baul_run.py (BAUL_DRY=1 BAUL_SYNTH=1) | NOTES/dry/baul_run_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code) | synthetic end-to-end runs: synthetic Dirac block and V_L in every card, tiny sizes; card F-L with the synthetic texture and a synthetic u_vt |

  [Referee scratch checks, if any, to be added at the freeze.]""",
  """| scratchpad smoke_c12.py, smoke_c345.py (copies in NOTES/scratchpad_copies/) | console (smoke_c345_output.txt kept there; the rest not retained) | development tests of controls C1-C5: synthetic inputs; C4 re-evaluates recorded Test BAU run-1 points with the M_Delta band and chart restored (reproduces recorded numbers) |
| scratchpad probe_9x9.py, probe_prec.py (copies in NOTES/scratchpad_copies/) | console (not retained) | synthetic probes of the singlet completion and of the reconstruction residual floor |
| scratchpad smoke_v2.py (copy in NOTES/scratchpad_copies/) | console (not retained) | development test after the author's decisions: the new ceiling, V6-L's chart and C2 (synthetic) |
| scratchpad smoke_r1.py (copy in NOTES/scratchpad_copies/) | console (not retained) | development test after referee round 1: C1 with (d), C2, C5 (b) and the seed sets (synthetic or unit-free) |
| NOTES/scratchpad_copies/edit_helpers/ | none | the builder's patch and assembly scripts for the drafts and the scripts (they edit text and compute nothing) |
| NOTES/referee_scratch/ref1_checks.py | ref1_checks_output.txt | four-component parity identities, synthetic holomorphic 6 x 6 matrices, the p3 Clifford Pin lift, the vt < 0 cancellation measure on synthetic sigma, indicative Yukawa running; no T0 input |
| SR/scripts/baul_controls.py (BAUL_DRY=1) | NOTES/dry/baul_controls_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code), _run4 (draft v3 code) | dry runs of the controls (C4 as above; everything else synthetic or unit-free) |
| SR/scripts/baul_run.py (BAUL_DRY=1 BAUL_SYNTH=1) | NOTES/dry/baul_run_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code), _run4 (draft v3 code) | synthetic end-to-end runs: synthetic Dirac block and V_L in every card, tiny sizes; card F-L with the synthetic texture and a synthetic u_vt (runs 1-3 wrote the recorded vt of the F-L points, see above; run 4 does not) |

  [Later referee scratch checks, if any, to be added at the freeze.]""")

# ------------------------------------------------------------------------------------------------------------ 0.4
R("""- Changed: (i) card L-II and its real-vt variants keep the eight classes with vt < 0 (V-sgn the eight with vt > 0);
  (ii) the chart ceiling of |vt| is vt_ceil, the y_t^PS(m_R) = sqrt(4 pi) value (sec. 1.4, 2); (iii) the type-II CP
  vertex has f = 1, so the M_Delta band leaves the bracket and the fast objective (sec. 1.6); (iv) the seeds; (v) new:
  the per-point doublet quantities, the rule variant RV-YT1, the sub-flag EW-DOMINATED, the complex-vt variant V6-L,
  card F-L.""",
  """- Changed: (i) card L-II, its real-vt variants and its sub-scans keep the eight classes with vt < 0, card L-II+ the
  eight with vt > 0; (ii) the chart ceiling of |vt| is vt_ceil, the y_t^PS(m_R) = sqrt(4 pi) value (secs. 1.4, 2;
  L-II-Y: the RV-YT1 threshold; L-II-U: also the untuned edge); (iii) the type-II CP vertex has f = 1, so the M_Delta
  band leaves the bracket and the fast objective (sec. 1.6); (iv) the seeds; (v) new: the per-point doublet quantities,
  the rule variant RV-YT1, the sub-flags EW-DOMINATED and CEILING, the union labels, the doublet-content label, the
  sub-scans L-II-U and L-II-Y, the complex-vt card V6-L (option 1), card F-L.""")

R("""  run time inside the worker process for the duration of a job and restore them afterwards: VT_HI (log10 vt_ceil),
  M_DELTA (one value, m_R), eps_total (wrapped: the frozen function called with MDelta = None, its f = 1 branch), S_SCAN
  (the seeds) and IN['cap'] (V-capG only); the card's class list is filtered by sign.""",
  """  run time inside the worker process for the duration of a job and restore them afterwards: VT_HI (log10 vt_ceil;
  L-II-Y: log10 of the RV-YT1 threshold), vt_chart and _vt_mp (L-II-U only: wrapped with the untuned edge, sec. 2),
  M_DELTA (one value, m_R), eps_total (wrapped: the frozen function called with MDelta = None, its f = 1 branch), S_SCAN
  (the seeds) and IN['cap'] (V-capG only); passes is swapped for the RV-YT1 pass rule only inside the RV-YT1 label
  computation, and restored (referee r1 finding 7); the card's class list is filtered by sign.""")

R("""| sin^2 threshold of RV-YT1 | 1 - (m_t(m_R)/174)^2 = 0.7895447824474986 | sec. 3 |
| EW-DOMINATED threshold | sin^2 theta = 1/2 | sec. 3 |""",
  """| sin^2 threshold of RV-YT1 | 1 - (m_t(m_R)/174)^2 = 0.7895447824474986 | sec. 3 |
| vt threshold of RV-YT1 (L-II-Y ceiling, vt_yt1) | min(vt_EW (1 - 1e-9), 0.7895447824474986 vt_EW) = 2.0231155068855378e-10 GeV; log10 = -9.693979321099208 | secs. 2, 3 |
| L-II-U edge | min(vt_ceil, 24.75 w_BAU sigma_1^2 (1 - 1e-9)); 24.75 = (10^2 - 1)/4, i.e. Delta <= 10 | secs. 1.2, 2 |
| EW-DOMINATED threshold | sin^2 theta = 1/2 | sec. 3 |
| CEILING thresholds | y_t^PS > 2 (sin^2 theta > 0.9473861956) or abs(vt) >= 0.9 vt_ceil (sin^2 theta >= 0.8849272553, y_t^PS >= 1.352364) | sec. 3 |
| y_t^PS bins | <= 1, (1, 2], > 2 | sec. 3 |
| reported trilinear | mu_Phi/(kappa_L w_d) = tan theta/sqrt2 (sec. 1.3's normalisation) | secs. 1.3, 3 |""")

# ------------------------------------------------------------------------------------------------------------ 0.6
R("""4. **Seeds.** Scans: S + 100000 card + 10000 variant + 1000 draw + 10 class + history (Test BAU's formula) with card 0,
   draw 0, variant 0 (L-II), 1 (V-sgn), 2 (V3-L), 3 (V4-L), 4 (V-capG), 5 (V6-L), class the class index (0-7 for vt < 0
   and for V6-L's branch classes, 8-15 for vt > 0), history 0 (H1) or 1 (H2); S_A = 20260930400000, S_B = 20260930900000
   (192 seeds, disjoint from the scan seeds of Test
   BAU, BAU-E, BAU-S and BAU-D, calibration offsets included; C0). Calibration draws seed + 7, as in Test BAU. Controls:
   numpy default_rng(20260930960 + 10 k) for C1-C4 (k = 1-4); the synthetic texture of C5 and of the development runs:
   Haar V_L from default_rng(20260930960 + 50), D = (2e-3, 1, 60) GeV; the synthetic u_vt of the development card F-L:
   default_rng(20260930960 + 60).
5. **BROKEN, INCOMPLETE.** As Test BAU rule 7 (verdict lines "Test BAU-L: BROKEN" and "Test BAU-L: INCOMPLETE (...)").
   A job raises (and the run is INCOMPLETE) if an exact point has the wrong sign or |vt| > vt_ceil, or if its scan seeds
   differ from rule 4. Tolerances, grids, seeds, sizes and rules never change after the freeze.""",
  """4. **Seeds.** Scans: S + 100000 card + 10000 variant + 1000 draw + 10 class + history (Test BAU's formula) with card 0,
   draw 0, variant 0 (L-II), 1 (L-II+), 2 (V3-L), 3 (V4-L), 4 (V-capG), 5 (V6-L), 6 (L-II-U), 7 (L-II-Y), class the
   class index (0-7 for vt < 0 and for V6-L's branch classes, 8-15 for vt > 0), history 0 (H1) or 1 (H2);
   S_A = 20260930400000, S_B = 20260930900000 (256 seeds, disjoint from the scan seeds of Test BAU, BAU-E, BAU-S and
   BAU-D, calibration offsets included; C0). Calibration draws seed + 7, as in Test BAU. Controls: numpy
   default_rng(20260930960 + 10 k) for C1-C4 (k = 1-4) and default_rng(20260930960 + 15) for C1 (d) (iii); the synthetic
   texture of C5 and of the development runs: Haar V_L from default_rng(20260930960 + 50), D = (2e-3, 1, 60) GeV; the
   synthetic u_vt of the development card F-L: default_rng(20260930960 + 60).
5. **BROKEN, INCOMPLETE.** As Test BAU rule 7 (verdict lines "Test BAU-L: BROKEN" and "Test BAU-L: INCOMPLETE (...)").
   A job raises (and the run is INCOMPLETE) if an exact point has the wrong sign (0 for V6-L), if its |vt| exceeds its
   card's chart ceiling (vt_ceil; L-II-Y: vt_yt1) by more than the factor (1 + 1e-12), if an exact point of L-II-U is
   TUNED (Delta > 10 (1 + 1e-9)), or if the job's scan seeds differ from rule 4. Tolerances, grids, seeds, sizes and
   rules never change after the freeze.""")

R("""   BAUL_SYNTH and BAUL_SYNTH without BAUL_DRY. The synthetic run (BAUL_SYNTH) uses the synthetic texture of rule 4 in
   every card and, in card F-L, also a synthetic u_vt, so it produces no T0 quantity.""",
  """   BAUL_SYNTH and BAUL_SYNTH without BAUL_DRY. The synthetic run (BAUL_SYNTH) uses the synthetic texture of rule 4 in
   every card and, in card F-L, also a synthetic u_vt, and it does not write the recorded vt of the F-L points, so it
   produces no T0 quantity and no classification of a recorded point.""")

# ------------------------------------------------------------------------------------------------------------ 1.1
R("""- Neutral components: x_L^0 in X_L with (T3L, T3R, B-L) = (+1/2, 0, -1), x_R^0 in X_R with (0, +1/2, -1); phi_1^0
  (+1/2, -1/2, 0) and phi_2^0 (-1/2, +1/2, 0) in Phi with vevs kappa and kappa'. <x_L^0> = w_L/sqrt2 and
  <x_R^0> = w_d/sqrt2 (the same normalisation for both, as P requires); w_d real by a B-L and T3R rotation.""",
  """- Neutral components: x_L^0 in X_L with (T3L, T3R, B-L) = (+1/2, 0, -1), x_R^0 in X_R with (0, +1/2, -1); phi_1^0
  (+1/2, -1/2, 0) and phi_2^0 (-1/2, +1/2, 0) in Phi. <x_L^0> = w_L/sqrt2 and <x_R^0> = w_d/sqrt2 (the same
  normalisation for both, as P requires), <phi_1^0> = kappa/sqrt2 and <phi_2^0> = kappa'/sqrt2 (the same normalisation,
  which sec. 1.4's M_W formula uses; referee r1 finding 13); w_d real by a B-L and T3R rotation.""")

R("""- P-type parity (Test LR, D6 and LR.1): F <-> (F^c)^dag, X_L <-> X_R, Phi -> Phi^dag. A general phase convention
  X_L -> e^{i beta} X_R, X_R -> e^{-i beta} X_L is carried along to show that nothing depends on it.""",
  """- P-type parity (Test LR, D6 and LR.1): F <-> (F^c)^dag, X_L <-> X_R, Phi -> Phi^dag. Two discrete properties of P
  enter the sign of the doublet type II (sec. 1.2; referee r1 finding 1):
  - **Fermions (derived): P^2 = -1.** On a four-component spinor P acts as psi(t, x) -> eta gamma^0 psi(t, -x), so
    P^2 = eta^2. The construction's Pin lift of the LR parity in Cl(1,3) x Cl(6,4) (the basis of
    SR/notes/missing_ingredients_2026-09-22/working/stage2/p3_parity_lr.py) is P_total = g1 g2 g3 g10 g11 g12, the
    product of the three base spatial and the three fibre shift gammas. It squares to -1, it commutes with the total
    chirality and with the total real structure (J^2 = +1, J commuting with Gamma: the Majorana-Weyl content), and its
    spacetime factor is i gamma^0 (eta = +-i). The same holds with every sign flipped; a base-only lift has P^2 = +1 but
    no real structure (J^2 = -1); Test LR's fibre-only lift Gamma6 Gamma7 Gamma8 squares to +1 and, paired with a real
    spacetime factor, would give the opposite sign. So the construction's fermion parity is the imaginary one (control
    C1 (d); sec. 1.8).
  - **Precursors (declared): P^2 = +1 or -1 on X.** A phase convention X_L -> e^{i beta} X_R, X_R -> s e^{-i beta} X_L
    is carried along. s = +1 is the X-parity P (P^2 = +1 on X; Test LR's X_L <-> X_R, with D7's real mu_Phi); s = -1 is
    P o Z2^L (P^2 = -1 on X, the SU(4) centre element, a gauge transformation). The construction does not fix s: the
    cone content is exactly invariant under Z2^L (S2 sec. D1: X_L enters only through composite(X_L), and the Majorana
    operators are quadratic), so P and P o Z2^L are both P-type parities of everything the construction fixes (the
    fermions, D_F by conjugation, and J) and differ only on the declared soft term mu_Phi. Test LR itself recorded the
    doublet type II "with a free relative phase" (D7, R1). In option 1's content there is no Z2^L, but the same discrete
    choice sits in the phase of mu_Phi and of every X_L-odd coupling. Card L-II declares s = +1, card L-II+ declares
    s = -1; the two are co-decisive (sec. 3).""")

# ------------------------------------------------------------------------------------------------------------ 1.2
R("""- **Operators.** L contains -(c_R/Lambda) (F^c X_R)(F^c X_R) - (c_L/Lambda) (F X_L^*)(F X_L^*) + h.c., with c_R and
  c_L complex symmetric in flavour. P maps the first term onto the conjugate of the second, so c_L = c_R^* e^{2 i beta}
  (canonical: c_L = c_R^*; in four-component form f_L = f_R, as in Test BAU sec. 1.3). The antisymmetric SU(4) channel
  vanishes on the two identical lepton components.
- **Masses.** m_L^W = c_L (w_L^*)^2/Lambda and M_R^W = c_R w_d^2/Lambda; the barred ones are their conjugates. Hence
      m_L = rho M_R^*,   rho = e^{-2 i beta} (w_L/w_d)^2,   and   vt = -w_BAU rho.
  At the P-symmetric point (beta = 0, w_L = w_d) this is m_L = M_R^*: P maps the light Majorana term onto the conjugate
  heavy one. (The barred relation carries (w_L/w_d)^2, not its conjugate; the two agree for a real ratio.)
- **Sign.** rho > 0 (sec. 1.3), so vt = -w_BAU rho < 0 at every point: vt = -w_BAU (w_L/w_d)^2 = -w_L^2/(2 w_BAU).
- **Convention independence.** The common lepton rephasing nu_{L,R} -> e^{i a} nu_{L,R} keeps m_D Hermitian and maps
  (m_L, M_R) -> (e^{-2ia} m_L, e^{2ia} M_R), so rho is kept (a = pi/2 is Test BAU's dropped overall sign: G -> -G,
  vt unchanged); common flavour rotations and complex conjugation keep rho; beta drops out (sec. 1.3). The sign is
  physical: with S_u = +1 the light block is m_L - m_D M_R^{-1} m_D^T with m_L = rho M_R^*, rho > 0.
- **Reading.** For one flavour, m = rho M^* - d^2/M = e^{-i alpha} (rho |M| - d^2/|M|) for M = |M| e^{i alpha}: the two
  terms always oppose. In Test BAU's reconstruction (theta = pi) all eight branches exist and c_k >= 1 at every point
  (Test BAU sec. 1.4), so TUNED (Delta > 10) is common. The composite "triplet vev" <X_L^* X_L^*> is P-aligned by
  construction; a Delta_L vev aligned with the P image of <Delta_R> gives the same sign (vt = -(w/v_R) v_L^*, Test BAU
  sec. 1.3), while Test BAU-S's P_F gives the opposite one.
- S2 sec. D1's "vt_eff = w_L^2/w > 0" is the magnitude; in Test BAU's convention the sign is negative.""",
  """- **Operators.** L contains -(c_R/Lambda) (F^c X_R)(F^c X_R) - (c_L/Lambda) (F X_L^*)(F X_L^*) + h.c., with c_R and
  c_L complex symmetric in flavour. P maps the first term onto the conjugate of the second. The Majorana bilinear maps
  as psi_L^T C psi_L -> -eta^2 psi_R^T C psi_R (gamma^0T C gamma^0 = -C) and the Dirac one as
  psibar_L psi_R -> |eta|^2 psibar_R psi_L (so m_D = m_D^dag for every eta). With the construction's eta = +-i this gives
  c_L = c_R^* e^{2 i beta} (canonical: c_L = c_R^*; in four-component form f_L = f_R, as in Test BAU sec. 1.3); eta = +-1
  would give c_L = -c_R^* e^{2 i beta}. The relation does not depend on s (the sign squares away). The antisymmetric
  SU(4) channel vanishes on the two identical lepton components.
- **Masses.** m_L^W = c_L (w_L^*)^2/Lambda and M_R^W = c_R w_d^2/Lambda; the barred ones are their conjugates. Hence,
  with eta = +-i,
      m_L = rho M_R^*,   rho = e^{-2 i beta} (w_L/w_d)^2,   and   vt = -w_BAU rho
  (eta = +-1 would flip the sign of rho). At the P-symmetric point (beta = 0, w_L = w_d, s = +1) this is m_L = M_R^*:
  P maps the light Majorana term onto the conjugate heavy one; in general m_L = -eta^2 M_R^* there. (The barred relation
  carries (w_L/w_d)^2, not its conjugate; the two agree for a real ratio.)
- **The sign rule.** The tadpole (sec. 1.3) makes e^{-i beta} w_L real under the X-parity P (s = +1) and imaginary under
  P o Z2^L (s = -1), so rho = (e^{-i beta} w_L/w_d)^2 is positive or negative. For P-aligned vevs and S_u = +1:
      vt = (P^2 on fermions) x (P^2 on X) x w_BAU |w_L/w_d|^2,   |vt| = |w_L|^2/(2 w_BAU).
  With the construction's P^2 = -1 on fermions: card L-II (X-parity P, P^2 = +1 on X) has vt = -w_L^2/(2 w_BAU) < 0 at
  every point; card L-II+ (X-parity P o Z2^L, P^2 = -1 on X) has vt = +|w_L|^2/(2 w_BAU) > 0 at every point.
- **Conventions, and what is not one.** Conventions (they keep vt): the phase beta (it drops out, sec. 1.3); the common
  lepton rephasing nu_{L,R} -> e^{i a} nu_{L,R}, which keeps m_D Hermitian and maps (m_L, M_R) -> (e^{-2ia} m_L,
  e^{2ia} M_R), so rho is kept (a = pi/2 is Test BAU's dropped overall sign: G -> -G, vt unchanged); common flavour
  rotations; complex conjugation of every coupling; a rephasing of X_L by i (it moves the sign from mu's reality
  condition into the relation between c_L and c_R); composing P with a quarter turn of the U(1) of fermion number plus
  X number (it changes P^2 on fermions and P^2 on X together). Not conventions: the two discrete properties. Their
  product is kept by every field redefinition that keeps m_D Hermitian positive, and the two cases are physically
  distinct: for one flavour with |w_L| = w_d the light-heavy pair has masses M +- d when vt < 0 and a degenerate pair
  sqrt(M^2 + d^2) when vt > 0. The construction fixes P^2 = -1 on fermions (sec. 1.1); P^2 on X is declared (L-II,
  L-II+).
- **Reading.** For one flavour, m = rho M^* - d^2/M = e^{-i alpha} (rho |M| - d^2/|M|) for M = |M| e^{i alpha}: under
  the X-parity P (rho > 0) the two terms always oppose. In Test BAU's reconstruction (theta = pi) all eight branches
  exist, and Test BAU's cancellation measure (c_k = (|vt| r_k + 1/(w r_k))/sigma_k, Delta = max_k c_k, Test BAU
  sec. 1.4) has a closed form: for theta = pi, sigma_k = |1/(w r_k) - |vt| r_k| on every branch, so
      Delta = sqrt(1 + 4|vt|/(w_BAU sigma_1^2)) > 1   (the same on every branch; sigma_1 the smallest Takagi value)
  (referee r1 findings 3 and 17; referee scratch D: 4.4e-16 on 16000 synthetic branch points). A point is TUNED
  (Delta > 10) iff |vt| > 24.75 w_BAU sigma_1^2, which the search meets near the ceiling (sec. 0.3). Under P o Z2^L
  (rho < 0) the two terms add: Test BAU's vt > 0 half, with Delta = 1 and the existence edge |vt| <= w_BAU sigma_1^2/4.
  The composite "triplet vev" <X_L^* X_L^*> is aligned by construction; a Delta_L vev aligned with the P image of
  <Delta_R> gives vt < 0 (vt = -(w/v_R) v_L^*, Test BAU sec. 1.3), while Test BAU-S's P_F gives the opposite sign.
- S2 sec. D1's "vt_eff = w_L^2/w > 0" is the magnitude; in Test BAU's convention the sign is negative under the X-parity
  P and positive under P o Z2^L.""")

# ------------------------------------------------------------------------------------------------------------ 1.3
R("""- The terms linear in X_L of the renormalisable potential are mu_1 X_L^dag Phi X_R + mu_2 X_L^dag Phi~ X_R + h.c. P maps
  mu X_L^dag Phi X_R to mu e^{-2 i beta} (X_L^dag Phi X_R)^dag, so mu_i e^{-i beta} is real (canonical: mu_Phi real).
- The minimum of m_chi^2 |x_L|^2 + [x_L^* (mu_1 kappa + mu_2 kappa'^*) x_R + c.c.] is the linear tadpole
      w_L/w_d = -(mu_1 kappa + mu_2 kappa'^*)/m_chi^2   (Test LR D7: w_L ~ 2 mu_Phi v/(kappa_L w)).
  With theta-bar = 0, the bidoublet vevs are relatively real (Test LR, LR.4(ii)); with kappa real by a gauge choice,
  rho = [(mu_1 e^{-i beta}) kappa + (mu_2 e^{-i beta}) kappa']^2/m_chi^4 is the square of a real number, rho > 0.""",
  """- In the declared content (no (1,1,3) or (1,3,1) scalar, or kappa_T = 0; see below) the terms linear in X_L of the
  renormalisable potential are mu_1 X_L^dag Phi X_R + mu_2 X_L^dag Phi~ X_R + h.c. The X-parity P maps mu X_L^dag Phi X_R
  to mu e^{-2 i beta} (X_L^dag Phi X_R)^dag, so mu_i e^{-i beta} is real (canonical: mu_Phi real); P o Z2^L maps it to
  (-mu) e^{-2 i beta} (X_L^dag Phi X_R)^dag, so mu_i e^{-i beta} is imaginary (canonical: mu_Phi imaginary).
- The minimum of m_chi^2 |x_L|^2 + [x_L^* (mu_1 phi_1^0 + mu_2 phi_2^0*) x_R + c.c.] at the vevs of sec. 1.1 is the
  linear tadpole
      w_L/w_d = -(mu_1 kappa + mu_2 kappa'^*)/(sqrt2 m_chi^2)   (Test LR D7: w_L ~ 2 mu_Phi v/(kappa_L w)).
  (Draft v2 wrote it without the sqrt2, i.e. with <phi^0> = kappa; the factor does not touch the sign; referee r1
  finding 13.) With theta-bar = 0, the bidoublet vevs are relatively real (Test LR, LR.4(ii)); with kappa real by a
  gauge choice, rho = [(mu_1 e^{-i beta}) kappa + (mu_2 e^{-i beta}) kappa']^2/(2 m_chi^4) is the square of a real
  number under P (rho > 0) and of an imaginary one under P o Z2^L (rho < 0).
- **Normalisation of the reported trilinear.** With one bidoublet vev (kappa' = 0), mu_1 = mu_Phi and
  m_chi^2 = kappa_L w_d^2/2 (a portal kappa_L |X_L|^2 |X_R|^2 at <|x_R^0|^2> = w_d^2/2), the tadpole gives
  tan theta = |w_L|/kappa = sqrt2 |mu_Phi|/(kappa_L w_d), i.e. |mu_Phi|/(kappa_L w_d) = tan theta/sqrt2 (the builder's
  D4 normalisation: 0.71, 1.37 and 5.42 at the EW-DOMINATED threshold, the RV-YT1 threshold and the ceiling). Test LR
  D7's normalisation gives tan theta/2 (3.83 at the ceiling). Sec. 3 reports tan theta and tan theta/sqrt2 per point.""")

R("""- **Declared.** P does not force the coefficient of a dimension-five scalar operator linear in X_L to be real, for
  example lam1 [(X_L^dag Phi X_R)(X_R^dag X_R) + (X_R^dag Phi^dag X_L)(X_L^dag X_L)]/Lambda + h.c. (P maps the first
  operator to the second, not to its conjugate). Such a term shifts mu -> mu + lam1 w_d^2/(2 Lambda) and gives
  arg vt - pi = 2 arg(mu_eff): up to 0.07-1.5 rad for |lam1| = 1 if Lambda is the Majorana operator's own scale
  (<= 1.9e15 GeV, sec. 1.4), < 1e-3 rad at Mbar_Pl. The cone's Z2^L x Z2^R forbids it up to the soft mu_Phi breaking.
  Card L-II declares its absence, together with c_M = 0 (sec. 1.7): the minimal doublet content. A complex vt is covered
  only by the reported variant V6-L (Test BAU's V6 chart with the L-II overrides, sec. 2): what option 1's content could
  reach if such operators are present; the cone forbids them up to the soft mu_Phi breaking. (Test BAU's V6, which scans
  arg vt, passed in the triplet content.)""",
  """- **Declared: no complex dimension-five scalar operator linear in X_L.** P does not force the coefficient of such an
  operator to be real, for example lam1 [(X_L^dag Phi X_R)(X_R^dag X_R) + (X_R^dag Phi^dag X_L)(X_L^dag X_L)]/Lambda +
  h.c. (P maps the first operator to the second, not to its conjugate). Such a term shifts mu -> mu + lam1 w_d^2/(2
  Lambda) and moves arg vt from its canonical value (pi under P, 0 under P o Z2^L) by twice the phase it adds to mu_eff:
  up to 0.07-1.5 rad for |lam1| = 1 if Lambda is the Majorana operator's own scale (<= 1.9e15 GeV, sec. 1.4),
  < 1e-3 rad at Mbar_Pl. The cone's Z2^L x Z2^R forbids it up to the soft mu_Phi breaking.
- **Declared: no (1,1,3) or (1,3,1) scalar, or kappa_T = 0** (referee r1 finding 2). Option 1's content (Test M's,
  S1 A2: Phi + X_R + X_L + T_R + T_L) contains Test LR's (1,1,3) T_R and (1,3,1) T_L. With them the renormalisable,
  PS x U(1)_X-invariant term kappa_T Tr(X_L^dag X_R T_R Phi^dag) + kappa_T' Tr(X_L^dag X_R Phi^dag T_L) + h.c. is
  allowed (the referee's kappa, renamed to keep it apart from the bidoublet vev). P maps the first operator onto the
  conjugate of the second, so kappa_T' = kappa_T^* with kappa_T complex and free: lam1's structure without the 1/Lambda.
  In the one-sided vacuum T_R carries an induced vev <T_R^0> = O(w_d) (Test LR and Test J: the heavy-triplet exchange
  regime), so mu_eff = mu_Phi + O(kappa_T <T_R^0>) and arg vt moves from its canonical value by O(1) at the
  renormalisable level (equivalently, integrating T_R out gives lam1's operator with Lambda_eff ~ m_T^2/mu_T ~ w_d, where
  the bound "< 1e-3 rad at Mbar_Pl" does not apply). The cone forbids the term (Z2^L x Z2^R) and has no triplets anyway.
- **So** cards L-II and L-II+ declare the minimal doublet content: option 2's (no (1,1,3) or (1,3,1), or kappa_T = 0),
  c_M = 0 (sec. 1.7) and no complex dimension-five scalar operator linear in X_L. For option 1 with Test M's triplets vt
  is generically complex with an O(1) phase, and card V6-L (Test BAU's V6 chart with the L-II overrides, sec. 2) is
  option 1's card: labelled, printed as "option 1 (Test M content)", outside the doublet-content label. (Test BAU's V6,
  which scans arg vt, passed in the triplet content.)""")

# ------------------------------------------------------------------------------------------------------------ 1.4
R("""- M_W^2 = g^2 (kappa^2 + kappa'^2 + w_L^2)/4 in the same normalisation: w_L^2 < v^2 = 2 x 174^2 GeV^2 (Test BAU's
  v = 174 GeV kept). sin^2 theta = w_L^2/v^2 is the X_L share of the light Higgs (its vev direction).
- Hence |vt| = w_BAU (w_L/w_d)^2 = w_L^2/(2 w_BAU) < vt_EW = v^2/(2 w_BAU) = 2.5623822129684784e-10 GeV,
  w_L = sqrt(2 w_BAU |vt|), sin^2 theta = |vt|/vt_EW.
- The top Yukawa of the bidoublet at m_R: y_t^PS = m_t(m_R)/(174 cos theta), m_t(m_R) = 79.82319316226037 GeV. y_t^PS <= 1
  iff sin^2 theta <= 0.7895447824474986 (|vt| <= 2.0231e-10 GeV).""",
  """- M_W^2 = g^2 (kappa^2 + kappa'^2 + |w_L|^2)/4 in the same normalisation (sec. 1.1): |w_L|^2 < v^2 = 2 x 174^2 GeV^2
  (Test BAU's v = 174 GeV kept). sin^2 theta = |w_L|^2/v^2 is the X_L share of the light Higgs (its vev direction), and
  tan theta = |w_L|/sqrt(kappa^2 + kappa'^2).
- Hence |vt| = w_BAU |w_L/w_d|^2 = |w_L|^2/(2 w_BAU) < vt_EW = v^2/(2 w_BAU) = 2.5623822129684784e-10 GeV,
  |w_L| = sqrt(2 w_BAU |vt|), sin^2 theta = |vt|/vt_EW, under either X-parity.
- The top Yukawa of the bidoublet at m_R: y_t^PS = m_t(m_R)/(174 cos theta), m_t(m_R) = 79.82319316226037 GeV. y_t^PS <= 1
  iff sin^2 theta <= 0.7895447824474986 (|vt| <= 2.0231e-10 GeV); y_t^PS = 2 at sin^2 theta = 0.9473861956.""")

R("""  1.7 % below the EW edge. RV-YT1 keeps the stronger y_t^PS <= 1 as a rule variant (sec. 3).""",
  """  1.7 % below the EW edge. RV-YT1 keeps the stronger y_t^PS <= 1 as a rule variant (sec. 3).
- The ceiling bounds y_t^PS at m_R; it is not perturbativity up to a cutoff. Indicative one-loop running (referee r1
  finding 4, scratch E: Yukawa coefficient 9/2 or 7, gauge terms frozen at m_R) takes the coupling to 4 pi below
  1.35e15 GeV for y_t^PS(m_R) >~ 1.9-2.35, and below Mbar_Pl for y_t^PS(m_R) >~ 1.2-1.5. Hence the CEILING sub-flag, the
  y_t^PS bins and the sub-scan L-II-Y (secs. 2-3).""")

R("""  Lambda <= 1.9e15 GeV (cap) or 9.4e14 GeV (doubled cap). The doublet content has no renormalisable Majorana coupling to set its own ceiling; card L-II
  declares Test BAU's cap, so that the comparison isolates the doublet changes, and V-capG doubles it.""",
  """  Lambda <= 1.9e15 GeV (cap) or 9.4e14 GeV (doubled cap). The doublet content has no renormalisable Majorana coupling
  to set its own ceiling; cards L-II and L-II+ declare Test BAU's cap, so that the comparison isolates the doublet
  changes, and V-capG doubles it.""")

# ------------------------------------------------------------------------------------------------------------ 1.5
R("""- The Weinberg coefficient of (l h)(l h) from (F X_L^*)^2/Lambda is c sin^2 theta/Lambda = m_L/v^2: mhat^II = vt G^* in
  the type-II asymmetry and in the Delta L = 2 flag, as in Test BAU.""",
  """- The Weinberg coefficient of (l h)(l h) from (F X_L^*)^2/Lambda is c sin^2 theta/Lambda = m_L/v^2 with v = 246 GeV,
  i.e. m_L/(2 x 174^2) (referee r1 finding 13): mhat^II = vt G^* in the type-II asymmetry (Test BAU's eps^II, in its
  v = 174 GeV normalisation) and in the Delta L = 2 flag, as in Test BAU.""")

# ------------------------------------------------------------------------------------------------------------ 1.6
R("""  assignment, phantom switch and coupling switch. With mediators at >~ 1.5e14 GeV the idealisation is <~ 1 % for
  non-tail states (|f(y) - 1| <= 2/(3y)).""",
  """  assignment, phantom switch and coupling switch. With mediators at >~ 1.5e14 GeV the idealisation is <~ 1 % for
  non-tail states (|f(y) - 1| <= 2/(3y)).
- **Tail states (declared idealisation).** The wrapper applies f = 1 to every state. For tail states, and above all for
  M_i > m_chi, where the channel N -> l H' opens with the tan-enhanced coupling Y_nu sin theta, the EFT vertex does not
  hold. f = 1 for tail states is declared an idealisation covered by the tail rule: tail stages count in R_hi and supply
  at most half of R_lo (R_core,lo >= R_thr/2, Test BAU sec. 3), and in practice such states are unstaged in H2
  (M/T > 30) and Boltzmann-suppressed in H1 (referee r1 finding 12).""")

# ------------------------------------------------------------------------------------------------------------ 1.7
R("""- With P-type parity the partner of the singlet S_L is (S_L)^c = S^dag, so the nu-S coupling is y^* and M_S is real.""",
  """- With P-type parity the partner of the singlet S_L is (S_L)^c = S^dag, so the nu-S coupling is y^* and M_S is real.
  (This takes the singlet's intrinsic parity to be +-i, like the leptons'; with +-1, M_S is i times a real matrix, and
  the count and the conclusion below do not change; referee r1 finding 18.)""")

R("""  softly by mu_Phi, so c_M arises only radiatively); option 1's content has no such symmetry. Card L-II is the minimal
  doublet content with c_M = 0, declared, and the caveat is recorded (sec. 0.1).""",
  """  softly by mu_Phi, so c_M arises only radiatively); option 1's content has no such symmetry. Cards L-II and L-II+
  declare the minimal doublet content with c_M = 0, and the caveat is recorded (sec. 0.1).""")

# ------------------------------------------------------------------------------------------------------------ 1.8
R("""- The operator route: the light masses of the full holomorphic 6 x 6 (mpmath) equal those of Test BAU's mhat with
  vt = -w_BAU e^{-2 i beta} (w_L/w_d)^2 to 2e-14 (real ratio, complex ratio and random P convention); the + sign misses
  them by 2 % to 8000 %; the conjugated relation (w_L^*/w_d^*)^2 misses complex ratios by 0.3-55 %; at the P point
  M6^W = S (M6^W)^* S to 2e-26.""",
  """- The operator route (with the construction's c_L = c_R^* e^{2 i beta}, i.e. P^2 = -1 on fermions, and the X-parity
  P built in; referee r1 finding 15): the light masses of the full holomorphic 6 x 6 (mpmath) equal those of Test
  BAU's mhat with vt = -w_BAU e^{-2 i beta} (w_L/w_d)^2 to 2e-14 (real ratio, complex ratio and random P convention);
  the + sign misses them by 2 % to 8000 %; the conjugated relation (w_L^*/w_d^*)^2 misses complex ratios by 0.3-55 %;
  at the P point M6^W = S (M6^W)^* S to 2e-26.""")

R("""- The tadpole in a random P convention with relatively real bidoublet vevs: |Im rho|/|rho| <= 3e-15, rho > 0 (400 of
  400); complex with a spontaneous bidoublet phase. The dimension-five scalar caveat and the fermion-loop bound of 1.3.""",
  """- The tadpole in a random P convention with relatively real bidoublet vevs (X-parity P): |Im rho|/|rho| <= 3e-15,
  rho > 0 (400 of 400); complex with a spontaneous bidoublet phase. The dimension-five scalar caveat and the
  fermion-loop bound of 1.3.""")

R("""  18, 20, 21 for 3, 4, 5, 6 singlets; the GL(3,R) invariance to 6e-16.
- The static audit of bau_common.py (every use of M_Delta, the vertex, the chart and the cap).""",
  """  18, 20, 21 for 3, 4, 5, 6 singlets; the GL(3,R) invariance to 6e-16.
- The two discrete properties (control C1 (d), adapted from the referee's scratch A-C; dry controls run 4): the
  four-component identities for eta = 1 and i hold exactly (0); in the p3 basis the Clifford relations, P_total^2 = -1
  and [P_total, Gamma] = 0 hold to 0, the spacetime factor is i gamma^0, the fibre-only lift squares to +1, and both
  real structures (J^2 = +1) commute with Gamma and P_total; the operator route for the four combinations (P^2 on
  fermions, P^2 on X) reproduces vt = (P^2 on fermions)(P^2 on X) w_BAU |w_L/w_d|^2 to <= 6.4e-14, the opposite sign
  missing by >= 7 %.
- The closed form of Delta for vt < 0 (referee scratch D, with the frozen roots_batch): 4.4e-16 on 16000 synthetic
  branch points.
- The static audit of bau_common.py (every use of M_Delta, the vertex, the chart functions and VT_HI, and the cap).""")

for old, new in REPL:
    n = s.count(old)
    assert n == 1, (n, old[:120])
    s = s.replace(old, new)

# ------------------------------------------------------------------------------------------------------------ secs. 2-7
i2 = s.index('## 2. Cards (the frozen evaluators, wrapped by the doublet rules)')
im = s.index(MARK)
old_tail = s[i2:im]
# keep the frozen texts of C1 (a)-(c), C2 (a)-(b) and C4 verbatim
c1abc = old_tail[old_tail.index('  - (a) Through the frozen mpmath reconstruction'):old_tail.index('- **C2 the vertex**')]
c2ab = old_tail[old_tail.index('  - (a) The f = 1 wrapper equals'):old_tail.index('  - (c) Static audit of the pinned')]
c4 = old_tail[old_tail.index('- **C4 inheritance.**'):old_tail.index('- **C5 synthetic end-to-end.**')]
new_tail = pathlib.Path(__file__).with_name('draft_v3_secs2to7.txt').read_text(encoding='ascii')
BUDGET = """controls ~15-20 min (dry
  run 4, with other sessions loading the CPU: 1192 s, of which tables 301 s and C5 846 s for sixteen tiny jobs); the run
  ~45-60 min wall (up to ~100 min if other sessions load the CPU; tables ~5 min), ~4-6 h CPU. The eight primary-size
  jobs (L-II, L-II+, V-capG and V6-L in H1 and H2; H1 ~1100-1600 s, H2 ~800-1100 s each) set the critical path; the eight
  variant-size jobs (V3-L, V4-L, L-II-U and L-II-Y) take ~550-800 s each, V3-L about twice that."""
new_tail = new_tail.replace('@@C1ABC@@\n', c1abc).replace('@@C2AB@@\n', c2ab).replace('@@C4@@\n', c4)
new_tail = new_tail.replace('@@BUDGET@@\n', BUDGET + '\n\n')
assert '@@' not in new_tail
s = s[:i2] + new_tail + s[im:]

assert s.count(MARK) == 1 and s.rstrip('\n').endswith(MARK)
s.encode('ascii')
long_lines = [(k + 1, len(x)) for k, x in enumerate(s.split('\n')) if len(x) > 120 and not x.startswith('|')]
DST.write_bytes(s.encode('ascii'))
print('written', DST, len(s), 'chars', s.count('\n'), 'lines; long non-table lines:', long_lines)
