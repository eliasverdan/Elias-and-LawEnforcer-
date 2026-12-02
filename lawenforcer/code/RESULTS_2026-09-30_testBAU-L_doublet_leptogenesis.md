# Test BAU-L: leptogenesis in the doublet content (the X_L type II) -- frozen protocol (30 September 2026)

*Written at the author's request ("lets do 1 2 and 3", item 2 of SR/notes/outside_dynamics_2026-09-30/SCOPING.md
sec. 2), after Test BAU (SR/RESULTS_2026-09-29_testBAU_baryogenesis.md), Test BAU-E and Test BAU-S
(SR/RESULTS_2026-09-30_testBAU-S_typeII_sign.md), from the author's design brief NOTES/design_brief.txt. A builder
re-derived the brief independently (NOTES/derivations.txt: the sign agrees for the X-parity P; two corrections and the
parameter count of sec. 1.7 are taken from it) and built the scripts (NOTES/build_report.txt, with the author's decisions
on its issues in secs. 3 and 8). An independent referee (NOTES/referee_r1.txt, round 1: READY AFTER FIXES) showed that
the sign rests on two discrete properties of the parity, of which the construction fixes one (the fermions') and not the
other (the precursors'). The author's decisions on its findings are written in (build report sec. 9): the two X-parity
declarations are co-decisive cards (secs. 1.1-1.2), option 1's triplet content is card V6-L's (sec. 1.3), and two
sub-scans and new reports cover the ceiling (secs. 2-3). A second round (NOTES/referee_r2.txt: READY AFTER FIXES) found
the label rules inconsistent where one card's domain contains another's; the author's decisions are written in (build
report sec. 10): L-II's union includes L-II-Y, V3-L, V-capG and V6-L take pooled labels (sec. 2), and the sub-flag
TUNE-EDGE marks a PASS at the tuning tolerance (sec. 3). Everything above the marker line is frozen at the freeze;
results are appended below it, verdict first, deviations recorded there. SR = spectral_route_2026-09/,
NOTES = SR/notes/test_bau_l_2026-09-30/.*

## 0. Question, status and rules

### 0.1 The question

- Test BAU's decisive card T0-P(real) passed in both histories in the TRIPLET content: the type-II term vt G^* comes from
  the vev of Delta_L, the (10,3,1) partner of the carrier Delta_R (10,1,3). Test BAU-S then derived vt > 0 from the
  fermion-induced tadpole under the triplet parities P_F.
- Both remaining dynamics routes live in the DOUBLET content: X_R (4,1,2) as the carrier, its parity partner X_L (4,2,1),
  the bidoublet Phi, and no (10,1,3). Option 1 (MPP, Test M) and option 2 (the W_B cone, Test S) both need it
  (SR/notes/outside_dynamics_2026-09-30/S1_planck_criticality.txt sec. B1, D1; S2_topological_vacuum.txt secs. A5, C2,
  D1). There the Majorana masses come from dimension-five operators, and the left-handed Majorana term from the vev w_L of
  the lepton-like component of X_L, induced by the P-allowed trilinear mu_Phi X_L^dag Phi X_R (Test LR, D7).
- **Question.** Can the texture T0 make the baryon asymmetry in the doublet content, under Test BAU's two declared
  histories, and under which of the two X-parity declarations?
- **Declared minimal doublet content** (option 2's, the cone content; cards L-II and L-II+): the dimension-five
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
  printed as "option 1 (Test M content)", with its label pooled with L-II's and L-II+'s points, which its domain
  contains (sec. 2); its label does not enter the doublet-content label. L-II and L-II+ cover option 1 only with
  kappa_T = 0 declared.
- **Scope.** A FAIL of the doublet content (neither L-II nor L-II+ PASS) does not cover: c_M != 0 (for example a
  singlet-fermion completion, sec. 1.7); a complex vt, including option 1's triplet content with kappa_T != 0 (V6-L
  reports it; a spontaneous bidoublet phase would also violate theta-bar = 0); y_t^PS(m_R) > sqrt(4 pi) (the decisive
  ceiling, sec. 1.4); a light X_L doublet; the other sign classes of M_u; non-thermal N production; histories other than
  H1 and H2. A FAIL of L-II alone does not cover the X-parity P o Z2^L (card L-II+), and a FAIL of L-II+ alone does not
  cover the X-parity P (card L-II).

### 0.2 The answer of the derivation (sec. 1), in brief

- **Sign.** For P-aligned vevs and S_u = +1, in Test BAU's convention the doublet type II obeys the sign rule
  vt = (P^2 on fermions) x (P^2 on X) x w_BAU |w_L/w_d|^2, with |vt| = |w_L|^2/(2 w_BAU) (secs. 1.2-1.3). The
  construction's P^2 = -1 on fermions gives vt = -|w_L|^2/(2 w_BAU) < 0 at every point under the X-parity P (card L-II)
  and vt = +|w_L|^2/(2 w_BAU) > 0 at every point under P o Z2^L (card L-II+). The phase convention beta, the rephasings,
  the flavour rotations and complex conjugation do not change vt; the two X-parities are physically distinct (sec. 1.2).
- **Cancellation (vt < 0).** In every Takagi direction the doublet type II of L-II opposes the type-I term: Test BAU's
  cancellation measure is Delta = sqrt(1 + 4|vt|/(w_BAU sigma_1^2)) > 1 at every point, on every branch, so a point is
  TUNED (Delta > 10) iff |vt| > 24.75 w_BAU sigma_1^2 (sec. 1.2). Under L-II+ the two terms add (Delta = 1).
- **Size.** |vt| = |w_L|^2/(2 w_BAU) and sin^2 theta = |w_L|^2/v^2 = |vt|/vt_EW, the X_L share of the light Higgs, with
  vt_EW = v^2/(2 w_BAU) = 174^2/w_BAU = 2.5623822e-10 GeV (the EW edge w_L < v, sec. 1.4). The EW edge is kinematic:
  there the bidoublet vev vanishes and y_t^PS(m_R) diverges. The decisive ceiling is the perturbative one,
  y_t^PS(m_R) <= sqrt(4 pi): |vt| <= vt_ceil = 0.98325 vt_EW = 2.5194687e-10 GeV (sec. 1.4).
- **Vertex.** The Delta_L-exchange vertex with f(y) and the M_Delta band is replaced by the EFT vertex f = 1 (sec. 1.6).
- So the doublet content is decided by two co-decisive cards: Test BAU's T0-P(real) with f = 1 restricted to vt < 0
  and |vt| <= vt_ceil (L-II, whose label is taken over the union with its sub-scans L-II-U and L-II-Y), or to vt > 0
  and |vt| <= min(vt_ceil, w_BAU sigma_1^2/4) (L-II+) (sec. 2).

### 0.3 Not blind

- The author read Test BAU run 1 and Test BAU-S before designing Test BAU-L. H1's 7 strict passes all have vt > 0; H2
  has 17 strict passes with vt > 0 and 7 with vt < 0 (class 2) at |vt| = 1.9e-10 to 5.0e-10 GeV, Delta 1.8-9.7. The
  author computed vt_EW ~ 2.57e-10 GeV before the freeze, and so knows that some recorded class-2 points lie inside the EW
  edge (with sin^2 theta >= 0.74) and that the H1 passes have the wrong sign for L-II (the X-parity P). Test BAU-S
  run 1: every P_F strict pass has vt > 0.
- L-II+ (co-decisive since referee round 1) is Test BAU's vt > 0 half of T0-P(real) with f = 1, new seeds and the
  ceiling min(vt_ceil, w_BAU sigma_1^2/4). The author knows its recorded counterpart: Test BAU's vt > 0 strict passes
  (7 in H1, 17 in H2, with the M_Delta band vertex) and Test BAU-S's P_F passes (all vt > 0); its prior (sec. 5)
  reflects this.
- The builder read the same records (the results sections of Test BAU and Test BAU-S).
- The builder's synthetic dry runs (synthetic textures only; no T0 input) showed that the polish drives vt < 0 points to
  the |vt| ceiling (every vt < 0 synthetic job had exact points at the ceiling; with the draft-v1 ceiling vt_EW this
  meant y_t^PS ~ 4e3, which led to the perturbative ceiling of sec. 1.4), and the synthetic derivation checks showed
  Delta > 10 at 66 % of synthetic vt < 0 branch points. The priors of sec. 5 were revised before the freeze because of
  the latter. The author chose the ceiling y_t^PS(m_R) <= sqrt(4 pi) (build report I-13 (b)) over y_t^PS(m_R) <= 1
  (option (c)) knowing that the recorded class-2 passes start at sin^2 theta = 0.74 (y_t^PS = 0.90), so that (c) would
  have kept at most the lowest of them (referee r1 finding 9 (b)).
- Dry run 4 (draft v3 code, synthetic texture) showed the same drive to the edge in the untuned sub-scan L-II-U: its
  accepted points reach its edge, Delta = 10 (1 - 5e-9), and its strict passes have Delta up to that edge (the TUNED
  boundary, as the tail boundary was in Test BAU's run 1). The Delta range of the strict passes is reported (sec. 3),
  and the sub-flag TUNE-EDGE was added (referee r2 finding 3). The same run showed V3-L, V-capG and V6-L below the L-II
  union (FINE-TUNED-ONLY against PASS on the synthetic texture), which led to the pooled labels of sec. 2 (referee r2
  finding 2).
- The synthetic dry runs of drafts v1 and v2 (NOTES/dry/baul_run_run1.json to baul_run_run3.json, and one row of
  baul_run_run3_output.txt, "recorded -5.0000e-10") wrote the recorded vt of card F-L's seven rows. With Test BAU's JSON,
  F-L's counts inside the EW edge and inside the L-II domain could therefore be read off before the freeze; only its
  f = 1 R values and pass flags were unknown (referee r1 finding 9 (a)). These counts are declared not blind. From draft
  v3 on the synthetic card F-L does not write the recorded vt (dry run 4).
- Not computed before the freeze for any T0 input (T0's Dirac masses with V_CKM): any asymmetry, efficiency, R value or
  reconstruction under the doublet rules of cards L-II, L-II+ or their variants and sub-scans; card F-L (run with the
  run); the classification of the recorded vt < 0 strict passes against vt_EW or vt_ceil (not computed, but readable
  from the dry-run records, see above).
- Pre-freeze computations (inventory; logs under NOTES unless stated):

| script | runs / logs | what it computed |
|---|---|---|
| NOTES/deriv_checks.py | deriv_checks_run1_output.txt, deriv_checks_run2_output.txt | builder's derivation checks (sec. 1.8): synthetic Dirac matrices and unitaries only |
| scratchpad smoke_c12.py, smoke_c345.py (copies in NOTES/scratchpad_copies/) | console (smoke_c345_output.txt kept there; the rest not retained) | development tests of controls C1-C5: synthetic inputs; C4 re-evaluates recorded Test BAU run-1 points with the M_Delta band and chart restored (reproduces recorded numbers) |
| scratchpad probe_9x9.py, probe_prec.py (copies in NOTES/scratchpad_copies/) | console (not retained) | synthetic probes of the singlet completion and of the reconstruction residual floor |
| scratchpad smoke_v2.py (copy in NOTES/scratchpad_copies/) | console (not retained) | development test after the author's decisions: the new ceiling, V6-L's chart and C2 (synthetic) |
| scratchpad smoke_r1.py (copy in NOTES/scratchpad_copies/) | console (not retained) | development test after referee round 1: C1 with (d), C2, C5 (b) and the seed sets (synthetic or unit-free) |
| NOTES/scratchpad_copies/edit_helpers/ | none | the builder's patch and assembly scripts for the drafts and the scripts (they edit text and compute nothing) |
| NOTES/referee_scratch/ref1_checks.py | ref1_checks_output.txt | four-component parity identities, synthetic holomorphic 6 x 6 matrices, the p3 Clifford Pin lift, the vt < 0 cancellation measure on synthetic sigma, indicative Yukawa running; no T0 input |
| NOTES/referee_scratch/ref2_checks.py | ref2_checks_output.txt | the union rules on hand-made records; the labels and Delta values of the synthetic dry-run-4 records; no T0 input |
| scratchpad smoke_r2.py (copy in NOTES/scratchpad_copies/) | console (not retained) | development test after referee round 2: C0's constants and seeds, C1 (d), C5 (b), and the new label assembly on the synthetic dry-run-4 job records |
| SR/scripts/baul_controls.py (BAUL_DRY=1) | NOTES/dry/baul_controls_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code), _run4 (draft v3 code), _run5 (draft v4 code) | dry runs of the controls (C4 as above; everything else synthetic or unit-free) |
| SR/scripts/baul_run.py (BAUL_DRY=1 BAUL_SYNTH=1) | NOTES/dry/baul_run_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code), _run4 (draft v3 code), _run5 (draft v4 code) | synthetic end-to-end runs: synthetic Dirac block and V_L in every card, tiny sizes; card F-L with the synthetic texture and a synthetic u_vt (runs 1-3 wrote the recorded vt of the F-L points, see above; runs 4-5 do not) |

  [Later referee scratch checks, if any, to be added at the freeze.]

### 0.4 What is inherited, and declared constants

- Everything in the Test BAU protocol above its marker (prefix sha256 08e76264...f13e), except as stated in secs. 1-3:
  conventions (1.1), inputs (0.4), texture (1.2), the P-type seesaw form mhat = vt G^* + m_D (w G)^{-1} m_D^T (1.3), the
  reconstruction theorem and existence (1.4), heavy basis and washout parameters (1.5), the type-I asymmetry and the gauge
  dilution (1.6), the histories and the tail rule (1.7), stages and scheme (1.8), precision (1.9), the scan algorithm
  (2.4), the bracket's T_start, regime, phantom and coupling axes, the overlap and heavier-state rules, the Delta L = 2
  flag, the pass rule, HIERARCHICAL, TUNED, the labels with their reasons, MARGINAL, the search diagnostics, the rule
  variants RV-HIER10, RV-TUNE100 and RV-SEQ, and the reported quantities (3).
- Changed: (i) card L-II, its real-vt variants and its sub-scans keep the eight classes with vt < 0, card L-II+ the
  eight with vt > 0; (ii) the chart ceiling of |vt| is vt_ceil, the y_t^PS(m_R) = sqrt(4 pi) value (secs. 1.4, 2;
  L-II-Y: the RV-YT1 threshold; L-II-U: also the untuned edge); (iii) the type-II CP vertex has f = 1, so the M_Delta
  band leaves the bracket and the fast objective (sec. 1.6); (iv) the seeds; (v) new: the per-point doublet quantities,
  the rule variant RV-YT1, the sub-flags EW-DOMINATED, CEILING and TUNE-EDGE, the union and pooled labels, the
  doublet-content label, the sub-scans L-II-U and L-II-Y, the complex-vt card V6-L (option 1), card F-L.
- The Test BAU scripts are imported unchanged. As Test BAU-S did, the new scripts set module-level names of bau_common at
  run time inside the worker process for the duration of a job and restore them afterwards: VT_HI (log10 vt_ceil;
  L-II-Y: log10 of the RV-YT1 threshold), vt_chart and _vt_mp (L-II-U only: wrapped with the untuned edge, sec. 2),
  M_DELTA (one value, m_R), eps_total (wrapped: the frozen function called with MDelta = None, its f = 1 branch), S_SCAN
  (the seeds) and IN['cap'] (V-capG only); passes is swapped for the RV-YT1 pass rule only inside the RV-YT1 label
  computation, and restored (referee r1 finding 7); the card's class list is filtered by sign.

| symbol | value | source |
|---|---|---|
| w_BAU | 1.1815567500730402e14 GeV | Test BAU 0.4 (M_WR = g_R w/sqrt2) |
| M_WR = m_R | 4.5179895474961920e13 GeV | Test BAU 0.4 |
| g_R | sqrt2 M_WR/w_BAU = 0.5407613381527401 | bau_common G_R |
| w_d | 2 M_WR/g_R = sqrt2 w_BAU = 1.670973580666771e14 GeV | sec. 1.4 (M_WR = g_R w_d/2) |
| v | sqrt2 x 174 GeV = 246.0731602 GeV (Test BAU's v = 174 GeV) | Test BAU 0.4 |
| vt_EW | v^2/(2 w_BAU) = 174^2/w_BAU = 2.5623822129684784e-10 GeV | sec. 1.4 |
| sin^2 of the ceiling | 1 - (m_t(m_R)/(174 sqrt(4 pi)))^2 = 0.9832525059135196 (y_t^PS(m_R) = sqrt(4 pi)) | sec. 1.4 |
| vt_ceil (chart ceiling) | min(vt_EW (1 - 1e-9), 0.9832525059135196 vt_EW) = 2.519468732009486e-10 GeV; log10 = -9.598691027107778 | sec. 1.4, 2 |
| m_t(m_R) | 79.82319316226037 GeV (T0's third Dirac mass) | Test BAU 0.4 |
| sin^2 threshold of RV-YT1 | 1 - (m_t(m_R)/174)^2 = 0.7895447824474986 | sec. 3 |
| vt threshold of RV-YT1 (L-II-Y ceiling, vt_yt1) | min(vt_EW (1 - 1e-9), 0.7895447824474986 vt_EW) = 2.0231155068855378e-10 GeV; log10 = -9.693979321099208 | secs. 2, 3 |
| L-II-U edge | min(vt_ceil, 24.75 w_BAU sigma_1^2 (1 - 1e-9)); 24.75 = (10^2 - 1)/4, i.e. Delta <= 10 | secs. 1.2, 2 |
| EW-DOMINATED threshold | sin^2 theta = 1/2 | sec. 3 |
| CEILING thresholds | y_t^PS > 2 (sin^2 theta > 0.9473861956) or abs(vt) >= 0.9 vt_ceil (sin^2 theta >= 0.8849272553, y_t^PS >= 1.352364) | sec. 3 |
| y_t^PS bins | <= 1, (1, 2], > 2 | sec. 3 |
| TUNE-EDGE threshold | Delta > 9 at every strict pass of every PASS history (TUNED: Delta > 10) | sec. 3 |
| reported Delta count | strict passes with Delta <= 5 | sec. 3 |
| best R_pass | min(R_lo, 2 R_core_lo) over accepted, non-DL2, HIERARCHICAL, untuned points; a strict pass iff >= R_thr = 0.980392 | sec. 3 |
| reported trilinear | mu_Phi/(kappa_L w_d) = tan theta/sqrt2 (sec. 1.3's normalisation) | secs. 1.3, 3 |
| cap | M_3 <= 1.876547346944294e14 GeV (Test BAU's); V-capG 3.753094693888588e14 GeV | Test BAU 0.4; sec. 2 |

### 0.5 Pins

| item | sha256 |
|---|---|
| Test BAU protocol prefix | 2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63 |
| SR/scripts/bau_common.py | 06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da |
| SR/scripts/bau_controls.py | ea33a0eaf0dc0d581376a7ebaabbbec90e0251c08901f1418124d5e28e93b66d |
| SR/scripts/bau_run.py | ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621 |
| SR/results/bau_run_run1.json (card F-L, control C4) | bac736816bc79ae52d68735c11b1d58250c82f95a0a2cf911837d21cd82df886 |

### 0.6 Rules

1. **Freeze.** As Test BAU rule 1, for this file: the prefix is the raw bytes up to and including the last line of this
   frozen text (the marker line, which begins "(Results follow below"); the marker occurs once; every script recomputes
   the sha256 and aborts on mismatch (EXPECTED_L_SHA in SR/scripts/baul_common.py, set at the freeze).
2. **Runtime and logs.** As Test BAU rules 2 and 4 (CPython 3.12.14 with SR/scripts/_deps; ASCII output; a log per script
   and run, never overwritten; JSON records; each script prints and records its own sha256), with file names
   SR/results/baul_<name>_runN_output.txt, baul_<name>.json and baul_<name>_runN.json.
3. **Order.** baul_controls.py first; baul_run.py aborts unless baul_controls.json of the same run and prefix records
   every control C0-C5 passing.
4. **Seeds.** Scans: S + 100000 card + 10000 variant + 1000 draw + 10 class + history (Test BAU's formula) with card 0,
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
   rules never change after the freeze.
6. **Workload.** Fixed by this protocol; the estimates of sec. 7 are not rules, and a slower run is not cut.
7. **Development guards.** With EXPECTED_L_SHA = 'TO_BE_FROZEN' every script refuses a real run. BAUL_DRY=1 (development)
   writes only into NOTES/dry/ and a real run writes only into SR/results; baul_run.py refuses BAUL_DRY without
   BAUL_SYNTH and BAUL_SYNTH without BAUL_DRY. The synthetic run (BAUL_SYNTH) uses the synthetic texture of rule 4 in
   every card and, in card F-L, also a synthetic u_vt, and it does not write the recorded vt of the F-L points, so it
   produces no T0 quantity and no classification of a recorded point.
8. **Deviations.** Anything the implementation does that this protocol does not specify is an IMPLEMENTATION CHOICE,
   listed in the code and printed at the top of every log.

## 1. Derivation (frozen)

### 1.1 Content and conventions

- Two-component fields, all left-handed Weyl: nu in F = (4,2,1), nu^c in F^c = (4bar,1,2); scalars X_L = (4,2,1),
  X_R = (4,1,2), Phi = (1,2,2). The SU(4) singlets are F X_L^* and F^c X_R.
- Neutral components: x_L^0 in X_L with (T3L, T3R, B-L) = (+1/2, 0, -1), x_R^0 in X_R with (0, +1/2, -1); phi_1^0
  (+1/2, -1/2, 0) and phi_2^0 (-1/2, +1/2, 0) in Phi. <x_L^0> = w_L/sqrt2 and <x_R^0> = w_d/sqrt2 (the same
  normalisation for both, as P requires), <phi_1^0> = kappa/sqrt2 and <phi_2^0> = kappa'/sqrt2 (the same normalisation,
  which sec. 1.4's M_W formula uses; referee r1 finding 13); w_d real by a B-L and T3R rotation.
- Test BAU's barred convention (sec. 1.1 there) and the two-component one are related by M6 (barred, basis
  (nu_L, nu_R^c)) = (M6^W)^*, with M6^W = [[m_L^W, m_D^W], [m_D^W T, M_R^W]] the holomorphic mass matrix in (nu, nu^c)
  (Test BAU sec. 1.2: M^(W) = M^(4)*). Test BAU's seesaw is mhat = -(m_L - m_D M_R^{-1} m_D^T) = vt G^* +
  m_D (w G)^{-1} m_D^T with M_R = w G, w = w_BAU, so m_L = -vt G^* (Test BAU-S sec. 1.1).
- P-type parity (Test LR, D6 and LR.1): F <-> (F^c)^dag, X_L <-> X_R, Phi -> Phi^dag. Two discrete properties of P
  enter the sign of the doublet type II (sec. 1.2; referee r1 finding 1):
  - **Fermions (derived): P^2 = -1.** On a four-component spinor P acts as psi(t, x) -> eta gamma^0 psi(t, -x), so
    P^2 = eta^2. The construction's Pin lift of the LR parity in Cl(1,3) x Cl(6,4) (the basis of
    SR/notes/missing_ingredients_2026-09-22/working/stage2/p3_parity_lr.py) is P_total = g1 g2 g3 g10 g11 g12, the
    product of the three base spatial and the three fibre shift gammas. It squares to -1, it commutes with the total
    chirality and with the total real structure (J^2 = +1, J commuting with Gamma: the Majorana-Weyl content), and its
    spacetime factor is i gamma^0 (eta = +-i). i P_total anticommutes with J, so the J-compatible lift is unique up to
    sign: P^2 = -1 is forced, not chosen. The same holds with every sign flipped. With the base signature flipped and
    the fibre unchanged (Cl(3,1) x Cl(6,4), p - q = 4 mod 8) the lift squares to +1, but there is then no real structure
    with J^2 = +1 (J^2 = -1); Test LR's fibre-only lift Gamma6 Gamma7 Gamma8 squares to +1 and, paired with a real
    spacetime factor, would give the opposite sign. So the construction's fermion parity is the imaginary one (control
    C1 (d); sec. 1.8). This holds in the frame of the construction's Pin lift, in which the bosons built from D_F
    transform by conjugation; since composing P with a quarter turn of the U(1) of fermion number plus X number changes
    P^2 on fermions and P^2 on X together (sec. 1.2), only their product is frame-free (referee r2 finding 6).
  - **Precursors (declared): P^2 = +1 or -1 on X.** A phase convention X_L -> e^{i beta} X_R, X_R -> s e^{-i beta} X_L
    is carried along. s = +1 is the X-parity P (P^2 = +1 on X; Test LR's X_L <-> X_R, with D7's real mu_Phi); s = -1 is
    P o Z2^L (P^2 = -1 on X, the SU(4) centre element, a gauge transformation). The construction does not fix s: the
    cone content is exactly invariant under Z2^L (S2 sec. D1: X_L enters only through composite(X_L), and the Majorana
    operators are quadratic), so P and P o Z2^L are both P-type parities of everything the construction fixes (the
    fermions, D_F by conjugation, and J) and differ only on the declared soft term mu_Phi. Relative to the frame of the
    Pin lift, P^2 on X is the declared factor; Test LR's X_L <-> X_R is P^2 = +1 there. Test LR itself recorded the
    doublet type II "with a free relative phase" (D7, R1). In option 1's content there is no Z2^L, but the same discrete
    choice sits in the phase of mu_Phi and of every X_L-odd coupling. Card L-II declares s = +1, card L-II+ declares
    s = -1; the two are co-decisive (sec. 3).

### 1.2 Proposition (the doublet type II and its sign)

- **Operators.** L contains -(c_R/Lambda) (F^c X_R)(F^c X_R) - (c_L/Lambda) (F X_L^*)(F X_L^*) + h.c., with c_R and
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
  With the construction's P^2 = -1 on fermions: card L-II (X-parity P, P^2 = +1 on X) has vt = -|w_L|^2/(2 w_BAU) < 0
  at every point; card L-II+ (X-parity P o Z2^L, P^2 = -1 on X) has vt = +|w_L|^2/(2 w_BAU) > 0 at every point.
- **Conventions, and what is not one.** Conventions (they keep vt): the phase beta (it drops out, sec. 1.3); the common
  lepton rephasing nu_{L,R} -> e^{i a} nu_{L,R}, which keeps m_D Hermitian and maps (m_L, M_R) -> (e^{-2ia} m_L,
  e^{2ia} M_R), so rho is kept (a = pi/2 is Test BAU's dropped overall sign: G -> -G, vt unchanged); common flavour
  rotations; complex conjugation of every coupling; a rephasing of X_L by i (it moves the sign from mu's reality
  condition into the relation between c_L and c_R); composing P with a quarter turn of the U(1) of fermion number plus
  X number (it changes P^2 on fermions and P^2 on X together). Not conventions: the two discrete properties. Their
  product is kept by every field redefinition that keeps m_D Hermitian positive, and the two cases are physically
  distinct: for one flavour with |w_L| = w_d the light-heavy pair has masses M +- d when vt < 0 and a degenerate pair
  sqrt(M^2 + d^2) when vt > 0. The construction fixes P^2 = -1 on fermions in the frame of its Pin lift, where the
  bosons built from D_F transform by conjugation (sec. 1.1); relative to that frame P^2 on X is the declared factor
  (L-II, L-II+), and Test LR's X_L <-> X_R is P^2 = +1 there.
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
  P and positive under P o Z2^L.

### 1.3 The phase of w_L, and the declared minimal content

- In the declared content (no (1,1,3) or (1,3,1) scalar, or kappa_T = 0; see below) the terms linear in X_L of the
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
  D7's normalisation gives tan theta/2 (3.83 at the ceiling). Sec. 3 reports tan theta and tan theta/sqrt2 per point.
- Fermion loops give only a holomorphic w_L^2 term (S2 sec. D1): at leading log ~ 2 c_eff T_b w_L^2, <~ 3e3 GeV^2
  against m_chi^2 ~ 1e28 GeV^2, a phase shift <~ 2e-25 rad (NOTES/derivations.txt sec. 2.4).
- **Declared: no complex dimension-five scalar operator linear in X_L.** P does not force the coefficient of such an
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
  which scans arg vt, passed in the triplet content.)

### 1.4 Size: normalisation, the EW edge and the decisive ceiling

- A doublet carrier with <x_R^0> = w_d/sqrt2 gives M_WR = g_R w_d/2 (Test BAU's triplet carrier: M_WR = g_R w/sqrt2).
  With M_WR = m_R and g_R = sqrt2 M_WR/w_BAU: w_d = 2 M_WR/g_R = sqrt2 w_BAU. G = M_R/w_BAU is kept, so every Test BAU
  code path is unchanged.
- M_W^2 = g^2 (kappa^2 + kappa'^2 + |w_L|^2)/4 in the same normalisation (sec. 1.1): |w_L|^2 < v^2 = 2 x 174^2 GeV^2
  (Test BAU's v = 174 GeV kept). sin^2 theta = |w_L|^2/v^2 is the X_L share of the light Higgs (its vev direction), and
  tan theta = |w_L|/sqrt(kappa^2 + kappa'^2).
- Hence |vt| = w_BAU |w_L/w_d|^2 = |w_L|^2/(2 w_BAU) < vt_EW = v^2/(2 w_BAU) = 2.5623822129684784e-10 GeV,
  |w_L| = sqrt(2 w_BAU |vt|), sin^2 theta = |vt|/vt_EW, under either X-parity.
- The top Yukawa of the bidoublet at m_R: y_t^PS = m_t(m_R)/(174 cos theta), m_t(m_R) = 79.82319316226037 GeV. y_t^PS <= 1
  iff sin^2 theta <= 0.7895447824474986 (|vt| <= 2.0231e-10 GeV); y_t^PS = 2 at sin^2 theta = 0.9473861956.
- **The decisive ceiling.** The EW edge w_L < v is kinematic: as sin^2 theta -> 1 the bidoublet vev vanishes and y_t^PS
  (= y_nu^PS by T0) diverges. The decisive cards therefore stop at perturbativity, y_t^PS(m_R) <= sqrt(4 pi):
  sin^2 theta <= 1 - (m_t(m_R)/(174 sqrt(4 pi)))^2 = 0.9832525059135196, i.e.
      |vt| <= vt_ceil = min(vt_EW (1 - 1e-9), 0.9832525059135196 vt_EW) = 2.519468732009486e-10 GeV,
  1.7 % below the EW edge. RV-YT1 keeps the stronger y_t^PS <= 1 as a rule variant (sec. 3).
- The ceiling bounds y_t^PS at m_R; it is not perturbativity up to a cutoff. Indicative one-loop running (referee r1
  finding 4, scratch E: Yukawa coefficient 9/2 or 7, gauge terms frozen at m_R) takes the coupling to 4 pi below
  1.35e15 GeV for y_t^PS(m_R) >~ 1.9-2.35, and below Mbar_Pl for y_t^PS(m_R) >~ 1.2-1.5. Hence the CEILING sub-flag, the
  y_t^PS bins and the sub-scan L-II-Y (secs. 2-3).
- For orientation (not a result of this test): Test BAU-S's vt range 3.3e-11 to 1.45e-10 GeV corresponds to w_L =
  88-185 GeV, sin^2 theta = 0.13-0.57 (S1 B1(i)); Test BAU's recorded class-2 range 1.9e-10 to 5e-10 GeV starts at
  sin^2 theta = 0.74.
- **The heavy-mass cap.** M_R = c w_d^2/Lambda for the operator -(c/Lambda)(F^c X_R)^2, so at Test BAU's cap
  Lambda = c x 1.49e14 GeV = c x 0.89 w_d, and at V-capG's doubled cap c x 0.45 w_d: the dimension-five description of
  the heaviest state needs c >~ 1.1 (cap) or c >~ 2.2 (doubled cap) for Lambda > w_d, and c <= 4 pi gives
  Lambda <= 1.9e15 GeV (cap) or 9.4e14 GeV (doubled cap). The doublet content has no renormalisable Majorana coupling
  to set its own ceiling; cards L-II and L-II+ declare Test BAU's cap, so that the comparison isolates the doublet
  changes, and V-capG doubles it.

### 1.5 What does not change

- T0: M_nuD = M_u as mass matrices at m_R, both from <Phi>; below m_R the SM with one light doublet, so DIP's M_D(m_R)
  stands.
- The N_i couple to l and the light Higgs h through Y_nu cos theta = m_D/v (m_D = Y_nu 174 cos theta): h = m_D'/v, K_i,
  m_* and the washout are Test BAU's.
- The Weinberg coefficient of (l h)(l h) from (F X_L^*)^2/Lambda is c sin^2 theta/Lambda = m_L/v^2 with v = 246 GeV,
  i.e. m_L/(2 x 174^2) (referee r1 finding 13): mhat^II = vt G^* in the type-II asymmetry (Test BAU's eps^II, in its
  v = 174 GeV normalisation) and in the Delta L = 2 flag, as in Test BAU.
- M_WR = m_R, T_g = M_WR/13 and its band, the histories, the tail rule, the gauge dilution and the single-scale
  convention.

### 1.6 The type-II vertex: EFT form, and its implementation

- The CP asymmetry needs an absorptive part. The only open cut of the N_i -> l h vertex loop with the Weinberg vertex is
  through (l, h). The loop with the heavy X_L doublet (mass m_chi ~ w_d, declared above every non-tail state, sec. 0.1)
  is closed for non-tail states (M_i <= m_R/3 < m_chi), and the operator is local at M_i when its mediators lie far
  above M_i. So the type-II
  asymmetry is Test BAU's eps^II (sec. 1.6 there) with the vertex factor f = 1 (Antusch-King's y -> infinity limit;
  Hambye-Senjanovic's EFT form), and the M_Delta band leaves the bracket: one configuration per T_start, regime
  assignment, phantom switch and coupling switch. With mediators at >~ 1.5e14 GeV the idealisation is <~ 1 % for
  non-tail states (|f(y) - 1| <= 2/(3y)).
- **Tail states (declared idealisation).** The wrapper applies f = 1 to every state. For tail states, and above all for
  M_i > m_chi, where the channel N -> l H' opens with the tan-enhanced coupling Y_nu sin theta, the EFT vertex does not
  hold. f = 1 for tail states is declared an idealisation covered by the tail rule: tail stages count in R_hi and supply
  at most half of R_lo (R_core,lo >= R_thr/2, Test BAU sec. 3), and in practice such states are unstaged in H2
  (M/T > 30) and Boltzmann-suppressed in H1 (referee r1 finding 12).
- **Implementation.** In the pinned bau_common.py M_Delta enters only through eps_total's argument MDelta ->
  f_ak((MDelta/M)^2): the band M_DELTA in exact_from_mhat, the central m_R in the fast objective and as the central key
  of exact_from_mhat (the static audit of control C2 (c) lists every line). eps_total is wrapped to call the frozen
  function with MDelta = None, its own f = 1 branch, and M_DELTA is set to the single value m_R (the central key; the
  frozen code requires m_R to be a key of the band, so "one very large M_Delta" is not possible without editing it).

### 1.7 Why there is no linear-seesaw card

- S1 sec. B1(ii) proposed the singlet-fermion completion y (F^c X_R) S + P image + (1/2) M_S S S with
  m = -m_D M_R^{-1} m_D^T - eps (m_D + m_D^T), eps = w_L/w_d, "flavour fixed by M_u". That form needs the same holomorphic
  coupling y for nu^c-S and nu-S: C-type parity.
- With P-type parity the partner of the singlet S_L is (S_L)^c = S^dag, so the nu-S coupling is y^* and M_S is real.
  (This takes the singlet's intrinsic parity to be +-i, like the leptons'; with +-1, M_S is i times a real matrix, and
  the count and the conclusion below do not change; referee r1 finding 18.)
  Integrating S out exactly (holomorphic matrices, v_R = <x_R^0>, eps = <x_L^0>^*/v_R, real here):
  M_cc = A = -v_R^2 y M_S^{-1} y^T, M_Lc = m_D + eps B with B = -v_R^2 y^* M_S^{-1} y^T Hermitian, M_LL = eps^2 A^*.
  With three singlets, B A^{-1} = Omega = y^* y^{-1} (Omega Omega^* = 1), the eps^2 piece eps^2 (A^* - B A^{-1} B^T)
  vanishes identically, and
      m = -m_D A^{-1} m_D^T - eps (m_D Omega^T + Omega m_D^T).
  S1's form is Omega = 1, i.e. real y (then A = M_R^W is real). P does not impose it.
- Counting: the light sector depends on (y, M_S) only through y M_S^{-1} y^T and y^* M_S^{-1} y^T, which are invariant
  under y -> y T, M_S -> T^T M_S T for every real invertible T. So of the 24 real parameters only 15 combinations reach
  the light sector; given A (= M_R^W, fixed by the reconstruction), B = Omega A spans a three-parameter family. With
  n_S singlets the combinations number 15, 18, 20, 21 for n_S = 3, 4, 5, 6: B is a free Hermitian matrix only for six or
  more singlets.
- So the P-type completion is not a one-parameter card: it adds eps and at least three real parameters, and it shifts the
  lepton Dirac matrix by eps Omega A (of order eps M_3, 3-73 % of m_t(m_R), S1), breaking T0 in the heavy direction.
  In the general dimension-five EFT the same freedom is the mixed operator c_M (F X_L^*)(F^c X_R), Hermitian under P
  (nine real parameters); the three-singlet completion is a slice of it. The cone forbids c_M by its Z2^L x Z2^R (broken
  softly by mu_Phi, so c_M arises only radiatively); option 1's content has no such symmetry. Cards L-II and L-II+
  declare the minimal doublet content with c_M = 0, and the caveat is recorded (sec. 0.1).

### 1.8 Derivation-stage checks (NOTES/deriv_checks.py runs 1-2, control C1 (d), referee scratch; no T0 input)

- The operator route (with the construction's c_L = c_R^* e^{2 i beta}, i.e. P^2 = -1 on fermions, and the X-parity
  P built in; referee r1 finding 15): the light masses of the full holomorphic 6 x 6 (mpmath) equal those of Test
  BAU's mhat with vt = -w_BAU e^{-2 i beta} (w_L/w_d)^2 to 2e-14 (real ratio, complex ratio and random P convention);
  the + sign misses them by 2 % to 8000 %; the conjugated relation (w_L^*/w_d^*)^2 misses complex ratios by 0.3-55 %;
  at the P point M6^W = S (M6^W)^* S to 2e-26.
- The reconstruction route: through the frozen mpmath reconstruction with vt = -rho w_BAU, the Schur complement with
  m_L = +rho M_R^* reproduces mhat to 5e-16 (the floor is the 1e-17 antisymmetric part of the double-precision mhat), the
  opposite sign misses by >= 34 % (60 draws with type-II share >= 0.1).
- vt < 0: all eight branches exist at 4000 of 4000 synthetic points; min c_k = 1; Delta > 10 at 66 % of branch-points.
- The tadpole in a random P convention with relatively real bidoublet vevs (X-parity P): |Im rho|/|rho| <= 3e-15,
  rho > 0 (400 of 400); complex with a spontaneous bidoublet phase. The dimension-five scalar caveat and the
  fermion-loop bound of 1.3.
- The singlet completion: the identities of 1.7 to 1e-11, B Hermitian to 1e-15, B A^{-1} B^T = A^* to 4e-11, S1's form
  for real y to 5e-12 and off by up to O(1) (median 58 %) for complex y; the Jacobian of (y, M_S) -> (A, B) has rank 15,
  18, 20, 21 for 3, 4, 5, 6 singlets; the GL(3,R) invariance to 6e-16.
- The two discrete properties (control C1 (d), adapted from the referee's scratch A-C; dry controls run 4): the
  four-component identities for eta = 1 and i hold exactly (0); in the p3 basis the Clifford relations, P_total^2 = -1
  and [P_total, Gamma] = 0 hold to 0, the spacetime factor is i gamma^0, the fibre-only lift squares to +1, both real
  structures (J^2 = +1) commute with Gamma and P_total, and i P_total anticommutes with them (dry controls run 5: the
  J-compatible lift is unique up to sign); the operator route for the four combinations (P^2 on
  fermions, P^2 on X) reproduces vt = (P^2 on fermions)(P^2 on X) w_BAU |w_L/w_d|^2 to <= 6.4e-14, the opposite sign
  missing by >= 7 %.
- The closed form of Delta for vt < 0 (referee scratch D, with the frozen roots_batch): 4.4e-16 on 16000 synthetic
  branch points.
- The static audit of bau_common.py (every use of M_Delta, the vertex, the chart functions and VT_HI, and the cap).

## 2. Cards (the frozen evaluators, wrapped by the doublet rules)

- **L-II (co-decisive: the X-parity P).** Card T0-P(real) of Test BAU (physical mapping, S_u = +1, lepton-quark phases
  free, normal ordering, NuFIT-central (delta, s23^2)), both histories H1 and H2, with:
  - vt < 0 only: the eight classes with s = -1, class index 4 b_1 + 2 b_2 + b_3 (0-7);
  - the chart log10|vt| = -14 + u_vt (log10(vt_ceil) + 14), u_vt clipped to [0, 1 - 1e-9] (Test BAU's chart with its
    ceiling moved to vt_ceil = 2.519468732009486e-10 GeV, sec. 1.4); every class exists at every point (Test BAU
    sec. 1.4);
  - the EFT vertex f = 1 in the fast objective and in the bracket (sec. 1.6);
  - Test BAU's cap M_3 <= 1.876547346944294e14 GeV;
  - everything else as Test BAU: stages, bracket (without the M_Delta axis), overlap and heavier-state rules, the pass
    rule, HIERARCHICAL, TUNED, labels and search diagnostics;
  - primary sizes (16, 32, 8, 32, 4), seeds A and B;
  - its label is taken over the union with the sub-scans L-II-U and L-II-Y (the L-II union), and its RV-YT1 label over
    the points of that union with y_t^PS <= 1 (sec. 3; referee r2 finding 1).
- **L-II+ (co-decisive: the X-parity P o Z2^L).** As L-II with vt > 0: classes 8-15, chart ceiling
  min(vt_ceil, w_BAU sigma_1^2/4 (1 - 1e-9)) (Test BAU's existence edge for vt > 0 and the L-II ceiling); primary sizes.
  The doublet card under P o Z2^L (secs. 1.1-1.2): draft v2's reported variant V-sgn, renamed and made co-decisive.
  For vt > 0 the ceiling is almost always the existence edge (control C3 (c): w_BAU sigma_1^2/4 < vt_ceil at 1997 of
  2000 synthetic points), so L-II+ differs from Test BAU's vt > 0 half of T0-P(real) mainly by f = 1 and the seeds.
- **L-II-U (sub-scan of L-II: untuned; referee r1 finding 3).** As L-II with the point-dependent chart edge
  min(vt_ceil, 24.75 w_BAU sigma_1^2 (1 - 1e-9)), in the form of Test BAU's s = +1 chart (log10|vt| = -14 + u_vt
  (log10(edge) + 14); a class does not exist at a point whose edge is at or below 1e-14 GeV). Every chart point is
  untuned (Delta <= 10, sec. 1.2), and a TUNED exact point raises (rule 5). Variant sizes (15, 16, 4, 16, 2), both
  histories. Its exact points join L-II's union (sec. 3); its own labels are reported.
- **L-II-Y (sub-scan of L-II: y_t^PS <= 1; referee r1 finding 3).** As L-II with the chart ceiling at the RV-YT1
  threshold, |vt| <= vt_yt1 = 2.0231155068855378e-10 GeV (log10 = -9.693979321099208), so that RV-YT1 rests on a
  search of its own region. Variant sizes, both histories. Its exact points join L-II's union, and so its RV-YT1 label
  (sec. 3; referee r2 finding 1); its own labels are reported.
- **V3-L.** As L-II with (delta, s23^2) free over their NuFIT 6.0 3 sigma ranges (Test BAU V3); variant sizes
  (15, 16, 4, 16, 2). Its label is pooled with the L-II union (below).
- **V4-L.** As L-II with inverted ordering (Test BAU V4); variant sizes. Its label is its own (no containment, below).
- **V-capG.** As L-II with the cap doubled to M_3 <= 3.753094693888588e14 GeV (the doublet ceiling is not fixed by a
  renormalisable coupling, sec. 1.4); primary sizes. Its label is pooled with the L-II union (below).
- **V6-L (labelled: option 1, Test M's content; referee r1 finding 2).** As L-II with a complex vt: Test BAU's V6 chart
  (sec. 2.3 there: theta = arg vt = pi + (2 u_theta - 1) h over the existence window, h = pi if c* >= 1 and
  pi - arccos(c*) otherwise, c* = w_BAU sigma_1^2/(2|vt|) - 1, u_theta clipped to [1e-9, 1 - 1e-9]; |vt| log-uniform on
  [1e-14, vt_ceil]; the window fraction recorded), the eight branch classes (index 4 b_1 + 2 b_2 + b_3, 0-7), the f = 1
  vertex, Test BAU's cap, primary sizes, both histories. Option 1's card: with Test M's triplets vt is generically
  complex with an O(1) phase (sec. 1.3). Its label is pooled with the L-II union and L-II+ (below), printed as
  "option 1 (Test M content)", and does not enter the doublet-content label. The existence window closes at large |vt|
  (referee r1 finding 6, scratch F: at
  |vt| = 2.5e-10 GeV and w_BAU sigma_1^2 <= 1e-11 GeV the window fraction is <= 0.064, |arg vt - pi| <= 0.2 rad), so
  complex phases are reachable mainly at small |vt|, and V6-L near the ceiling is almost L-II.
- V3-L, V4-L, V-capG and the two sub-scans are variants of L-II (vt < 0); V6-L extends L-II to a complex vt around
  arg vt = pi.
- **Pooled labels (referee r2 finding 2).** A card whose domain contains another card's takes its label over the union
  of both cards' exact points, with the union rule of sec. 3: every exact point of the contained card is a valid point
  of the containing one (the same texture, histories, vertex, chart form and ceiling, and evaluation), so without the
  pooling a containing card could come out worse than the card it contains, only because the sub-scans are L-II's.
  - V3-L's label is taken over V3-L and the L-II union: the NuFIT-central (delta, s23^2) of L-II lie inside V3-L's
    3 sigma box.
  - V-capG's over V-capG and the L-II union: M_3 <= cap lies inside M_3 <= 2 cap, and the evaluation is otherwise the
    same.
  - V6-L's (option 1) over V6-L, the L-II union and L-II+: arg vt = pi is always inside V6-L's existence window, arg
    vt = 0 is inside it exactly where |vt| <= w_BAU sigma_1^2/4, which is L-II+'s edge, and the ceiling vt_ceil is the
    same. (Option 1's parameter space contains the cone's real-vt cases, kappa_T = 0 with either X-parity.)
  - V4-L keeps its own label: the inverted ordering contains no other card's domain.
  Each pooled label is printed; each card's own label is recorded and printed in the log. A pooled label is never worse
  than the L-II union's (for V6-L, than the doublet-content label); a better one says that the angles, the cap or the
  complex phase matter.
- **F-L (DETERMINATION, not blind; run with the run, not before).**
  - Points: the recorded strict passes (Test BAU's pass rule, HIERARCHICAL and not TUNED) of T0-P(real) in Test BAU run 1
    with vt < 0, both histories (the record holds 7, all H2, class 2). They bear on L-II (the X-parity P) only.
  - Each is evaluated exactly at its recorded chart point and class, in its recorded history, with Test BAU's own chart
    (so vt is the recorded value) and the f = 1 vertex.
  - Reproduction check: the heavy masses of that exact evaluation (Test BAU's mpmath route), m_1 and vt equal the
    recorded ones to 1e-9 relative; a row that fails is "not reproduced" and is left out of the counts (counted
    separately).
  - Per row: inside the EW edge iff |vt| < vt_EW; inside the L-II domain iff |vt| <= vt_ceil (y_t^PS <= sqrt(4 pi));
    |w_L|, sin^2 theta, tan theta, y_t^PS; R_lo, R_hi, R_core_lo, R_c; Test BAU's pass and strict flags; the L-II pass
    (inside the L-II domain, |vt| <= vt_ceil, and passing; the reading referee r1 finding 18 confirms) and the L-II
    strict flag (inside the L-II domain and strict); RV-YT1.
  - If card F-L raises, the verdict line and the JSON are still written, with "card F-L FAILED".
- **Rule variants** (computed from the same evaluations; they never change a card's primary label): RV-YT1 (sec. 3),
  RV-HIER10, RV-TUNE100, RV-SEQ (Test BAU sec. 2.3).
- **Jobs.** Sixteen (eight cards x two histories) in one pool of worker processes, longest first; card F-L in the main
  process. The record keys are '<card>|<history>' (sec. 7).

| card | variant index | classes | sizes (m, npol, nex, nover, ncal) | cap |
|---|---|---|---|---|
| L-II | 0 | 0-7 (vt < 0) | (16, 32, 8, 32, 4) | 1.876547346944294e14 |
| L-II+ | 1 | 8-15 (vt > 0) | (16, 32, 8, 32, 4) | 1.876547346944294e14 |
| V3-L | 2 | 0-7 | (15, 16, 4, 16, 2), 2^(m+1) samples | 1.876547346944294e14 |
| V4-L | 3 | 0-7 | (15, 16, 4, 16, 2) | 1.876547346944294e14 |
| V-capG | 4 | 0-7 | (16, 32, 8, 32, 4) | 3.753094693888588e14 |
| V6-L | 5 | 0-7 (branch classes, complex vt) | (16, 32, 8, 32, 4) | 1.876547346944294e14 |
| L-II-U | 6 | 0-7 (vt < 0, untuned edge) | (15, 16, 4, 16, 2) | 1.876547346944294e14 |
| L-II-Y | 7 | 0-7 (vt < 0, ceiling vt_yt1) | (15, 16, 4, 16, 2) | 1.876547346944294e14 |

## 3. Decisive quantities, labels and verdict line

- **Per point** (every exact point, in its record under "doublet"): |w_L| = sqrt(2 w_BAU |vt|), sin^2 theta =
  |vt|/vt_EW, tan theta, mu_Phi/(kappa_L w_d) = tan theta/sqrt2 (sec. 1.3's normalisation), y_t^PS(m_R) =
  m_t(m_R)/(174 cos theta) and its bin (<= 1, (1, 2], > 2), and the flags inside the EW edge, inside the L-II domain
  (|vt| <= vt_ceil (1 + 1e-12), y_t^PS <= sqrt(4 pi)), y_t^PS <= 1, sin^2 theta > 1/2, and ceiling point
  (y_t^PS > 2 or |vt| >= 0.9 vt_ceil).
- **Labels per card and history**: Test BAU's (EMPTY, PASS, FINE-TUNED-ONLY, FAIL, SEARCH-LIMITED, THEORY-LIMITED with its
  reasons), with Test BAU's pass rule, HIERARCHICAL, TUNED and search diagnostics, and the MARGINAL sub-flag. The primary
  label of a card is the better of its two histories (Test BAU's order).
- **L-II's label** (per history) is taken over the union of the exact points of L-II, L-II-U and L-II-Y (the L-II
  union; referee r2 finding 1), with Test BAU-S's union rule (its sec. 3, the P_F label over S and the profile
  together): PASS if some strict pass (Test BAU's pass rule, HIERARCHICAL and not TUNED) exists among the accepted
  points of the union; FINE-TUNED-ONLY if some pass but no strict one; with no pass, over the labels of the components:
  FAIL only if all are FAIL or EMPTY with at least one FAIL, EMPTY only if all are EMPTY, otherwise THEORY-LIMITED if
  any is THEORY-LIMITED (with its reasons), else SEARCH-LIMITED. MARGINAL on the union: in every PASS history the best
  strict R_lo of the union is below 3 R_thr. RV-HIER10, RV-TUNE100 and RV-SEQ of L-II are taken over the same union
  with their pass rules. The flags, the strict ranges and the strict records are the union's. The component labels
  are recorded and printed.
- **Pooled labels** of V3-L, V-capG and V6-L (sec. 2): the same union rule over the card's exact points and those of the
  L-II union (V6-L: and of L-II+), for the primary label, the rule variants (RV-YT1 over the pooled points with
  y_t^PS <= 1) and the sub-flags; the components' own labels are recorded, and the strict records carry their source
  card.
- **The doublet-content label** (the decisive item): the better of L-II's primary label (the union) and L-II+'s primary
  label (Test BAU's order), with the X-parity that gives it ("X-parity P" or "X-parity P o Z2^L"; "both" if the two rank
  equally, the label then printed "<a>/<b>" if they differ at equal rank). Both labels are printed. It carries the
  sub-flags of the card that gives it (under "both", the flags both carry; referee r2 finding 8). V6-L does not enter
  it.
- **EW-DOMINATED** (sub-flag on a PASS label): every strict pass of every history labelled PASS has sin^2 theta > 1/2.
  The threshold only marks "mostly X_L": any sizeable X_L share changes Test M's one-doublet matching (S1 B1: shares of
  0.13-0.57 already change it at or above its bound; referee r1 finding 5).
- **CEILING** (sub-flag on a PASS label; referee r1 finding 4): every strict pass of every history labelled PASS has
  y_t^PS > 2 or |vt| >= 0.9 vt_ceil. The first implies the second (y_t^PS > 2 means sin^2 theta > 0.9474, above
  0.9 x 0.9833), so the flag says |vt| >= 0.9 vt_ceil, sin^2 theta >= 0.8849 and y_t^PS >= 1.352 at every strict pass.
- **TUNE-EDGE** (sub-flag on a PASS label; referee r2 finding 3): every strict pass of every history labelled PASS has
  Delta > 9 (the TUNED threshold is Delta > 10). With the Delta range of the strict passes and the number of strict
  passes with Delta <= 5, both in the verdict line, it says whether a PASS rests on points at the tuning tolerance.
- The sub-flags (MARGINAL), EW-DOMINATED, CEILING and TUNE-EDGE are printed on every labelled card that carries them, the
  variants included (referee r1 finding 16).
- **RV-YT1**: a pass also needs y_t^PS(m_R) <= 1, i.e. sin^2 theta <= 0.7895447824474986. Per card the label follows Test
  BAU's label rule with this pass rule. For L-II (and for the pooled labels) it is taken over the exact points of the
  union with y_t^PS <= 1, with the union rule above (the components' labels: their RV-YT1 labels); its points are among
  the union's (L-II-Y included), so RV-YT1 is never better than L-II's label. A THEORY-LIMITED RV-YT1 label carries the
  reason "yt" first when some accepted point passes Test BAU's rule but not RV-YT1's; "near-miss" (Test BAU's "no other
  reason") is then dropped (referee r1 finding 8).
- **Best R_pass** (per history; referee r1 finding 3, r2 finding 5): the largest R_pass = min(R_lo, 2 R_core_lo) over
  the accepted, non-DL2, HIERARCHICAL and untuned (Delta <= 10) exact points of the L-II union, and over those of them
  with y_t^PS <= 1. Such a point is a strict pass iff R_pass >= R_thr (Test BAU's pass rule: R_lo >= R_thr and
  R_core_lo >= R_thr/2), so R_pass says how close the search came to a strict pass.
- **Reported for every PASS or FINE-TUNED-ONLY card** (and for the L-II union): Test BAU's list (sec. 3 there) and, over
  the strict passes, the ranges of sin^2 theta, |w_L|, tan theta, mu_Phi/(kappa_L w_d) and y_t^PS, and the numbers of
  strict passes with sin^2 theta > 1/2, with y_t^PS <= 1, in each y_t^PS bin, at ceiling points, with Delta <= 5 and
  with Delta > 9 (every exact point has y_t^PS <= sqrt(4 pi) by the chart ceiling); for V6-L also the ranges of |vt|,
  of arg vt and of the window fraction over the strict passes (Test BAU's report, as for its V6; referee r1 finding 6).
  For every card and history: the range of sin^2 theta over the accepted points, the largest |vt| of the exact points,
  and the card's own two best R_pass values.
- **Card F-L**: the counts {n, inside the EW edge, inside the L-II domain, pass, strict, RV-YT1 pass, not reproduced,
  not evaluated}, and the rows.
- **Verdict line:** "Test BAU-L: doublet content (cone) <label>[flags] under <parity> ; L-II (X-parity P, with L-II-U
  and L-II-Y) <label>[ (MARGINAL)][ EW-DOMINATED][ CEILING][ TUNE-EDGE] [H1 <label>, H2 <label>] ; L-II+ (X-parity
  P o Z2^L) <label>[flags] [H1 <label>, H2 <label>] ; strict ranges L-II H1 m1 [a, b] meV Sigma [c, d] meV mbb [e, f] meV
  sin2 [g, h] y_t [i, j] tan [k, l] Delta [m, n] (Delta <= 5: <count> of <n_strict>), H2 [...] ; strict ranges L-II+
  H1 [...], H2 [...] ; RV-YT1 (y_t <= 1 points of the L-II union) <label> [H1, H2] ; RV-HIER10 <label>, RV-TUNE100
  <label>, RV-SEQ <label> ; best R_pass (hierarchical untuned, L-II union) H1 <x> H2 <y>, y_t <= 1 H1 <x> H2 <y> ; V3-L
  (+ L-II union) <label>[flags] [H1, H2] ; V4-L (IO) <label>[flags] [H1, H2] ; V-capG (+ L-II union) <label>[flags]
  [H1, H2] ; option 1 (Test M content) V6-L (+ L-II union + L-II+) <label>[flags] [H1, H2] ; F-L: {counts}" ("H<n>
  none" where a history has no strict pass; "-" for a missing R_pass). A failed control gives "Test BAU-L: BROKEN", a
  failed job "Test BAU-L: INCOMPLETE (...)"; if card F-L raises, "; card F-L FAILED" is appended.

## 4. Controls (all must pass before baul_run.py runs; seeds rule 4)

- **C0 pins, constants and seeds.** This file's prefix hash and marker; the Test BAU prefix; the sha256 of the three Test
  BAU scripts and of bau_run_run1.json (sec. 0.5); Test BAU's K0 (runtime, dip_run.json and the typed inputs); the
  derived constants of sec. 0.4 against their definitions (w_d, vt_EW, the RV-YT1 threshold in sin^2 and in |vt| (the
  L-II-Y ceiling), the V-capG cap, m_t(m_R), the sin^2 of the ceiling, vt_ceil and its log10, the L-II-U edge factor
  24.75, the CEILING thresholds sin^2 0.9473861956 and 0.8849272553 and y_t^PS 1.352364, the TUNE-EDGE threshold 9
  and the Delta count threshold 5) to 1e-12 relative; the 256 scan seeds of sec. 2 distinct and, with the calibration
  offsets + 7, disjoint from every scan seed Test BAU, BAU-E, BAU-S and BAU-D can have used; the control seeds of rule 4
  (C1-C4, C1 (d) (iii), the synthetic texture and u_vt) disjoint from theirs.
- **C1 the sign** (synthetic or unit-free). (a)-(c) check the block algebra, the charts of the sign and the tadpole given
  the declared relations (c_L = c_R^* e^{2 i beta}, i.e. P^2 = -1 on fermions, and mu e^{-i beta} real, i.e. the
  X-parity P); they cannot test the discrete properties themselves, which (d) does (referee r1 finding 15).
  - (a) Through the frozen mpmath reconstruction with vt = -w_L^2/(2 w_BAU) (random Dirac masses near (1e-3, 0.3, 80) GeV,
    Haar V, random light data, |vt| log-uniform in [1e-12, vt_EW], random branch): the Schur complement of M6 with
    m_L = (w_L/w_d)^2 M_R^* equals -mhat to 1e-10 relative on at least 50 draws with a type-II share >= 0.1, and
    m_L = -(w_L/w_d)^2 M_R^* misses by more than 1e-2.
  - (b) The operator route: the light singular values of the holomorphic 6 x 6 built from c (F^c X_R)^2 and its P image
    (mpmath, dps 100) equal those of mhat with vt = -w_BAU e^{-2 i beta} (w_L/w_d)^2 to 1e-8, for at least 20 draws per
    kind (real ratio of either sign; complex ratio; random P convention with a P-aligned vev) with a type-II/type-I norm
    ratio in [0.1, 10]; the + sign misses by more than 1e-3; the conjugated relation equals it for real ratios (1e-8)
    and misses complex ones by more than 1e-3; vt is real and negative for P-aligned vevs.
  - (c) Invariances: the common lepton rephasing and the conjugation of every coupling keep rho and the light masses to
    1e-12; the tadpole vev in a random P convention with relatively real bidoublet vevs gives |Im rho|/|rho| <= 1e-12 and
    rho > 0 at 400 of 400 draws (recorded: how many draws with a spontaneous bidoublet phase give a complex rho).
  - (d) The two discrete properties (referee r1 finding 1).
    - (i) psi -> eta gamma^0 psi in the Dirac and Weyl representations: C g^T C^-1 = -g, g0^T C g0 = -C,
      g0 P_L g0 = P_R and P_L^T C = C P_L; psi_L^T C psi_L -> -eta^2 psi_R^T C psi_R and
      psibar_L psi_R -> |eta|^2 psibar_R psi_L for eta = 1 and eta = i; all to 1e-12.
    - (ii) The construction's Pin lift in the basis of p3_parity_lr.py (Cl(1,3) x Cl(6,4), Jordan-Wigner gammas, the
      fibre gammas multiplied by the base chirality): the Clifford relations, P_total = g1 g2 g3 g10 g11 g12 with
      P_total^2 = -1 and [P_total, Gamma] = 0, all to 1e-12, and a real structure J (the product of the real or of the
      imaginary gammas) with J^2 = +1, [J, Gamma] = 0 and [J, P_total] = 0, and i P_total anticommuting with J (the
      J-compatible lift is unique up to sign; referee r2 finding 7); recorded: the spacetime factor
      (g1 g2 g3) Gamma_base = i g0 and the fibre-only lift (g6 g7 g8)^2 = +1.
    - (iii) The operator route (holomorphic 6 x 6 in mpmath, as (b), with c_L = -(P^2 on fermions) c_R^* e^{2 i beta}
      and mu_i e^{-i beta} real (P) or imaginary (P o Z2^L)) for the four combinations (P^2 on fermions, P^2 on X) in
      {(-1, +1), (-1, -1), (+1, +1), (+1, -1)}: vt = (P^2 on fermions)(P^2 on X) w_BAU |w_L/w_d|^2 reproduces the
      light singular values to 1e-8 and the opposite sign misses by more than 1e-3, on at least 20 draws each with a
      type-II/type-I norm ratio in [0.1, 10]. The protocol's pair: P^2 = -1 on fermions with the X-parity P gives
      vt < 0 (L-II), with P o Z2^L vt > 0 (L-II+).
- **C2 the vertex** (synthetic).
  - (a) The f = 1 wrapper equals the frozen vertex at M_Delta = 1e12 max M (y >= 1e24) and dil (e^I + e^II) to 1e-15 of
    the largest |eps| (200 draws, M in [1e6, 1e15] GeV, above M_WR included).
  - (b) The bracket has no M_Delta axis: at least 6 synthetic points (both histories, L-II chart, vt < 0, no cap),
    evaluated with the wrapper and with the band restored but f = 1 in each configuration, have 3 x the configurations
    in the second evaluation and R_lo, R_hi, R_core_lo, R_core_hi, R_seq_lo, R_seq_hi, R_c, R_c_ph equal to 1e-12.
  - (c) Static audit of the pinned bau_common.py: the lines that mention M_DELTA (380, 1616), MDelta (782, 783),
    "eps_total(" (782, 1561, 1617), "f_ak(" (757, 783), VT_HI (375, 607, 615, 619, 631, 638), IN['cap'] (223, 1552,
    1606), "vt_chart(" (601, 1525) and "_vt_mp(" (622, 656) are exactly these.
  - (d) Sanity run: Test BAU's K3 passes with the overrides installed. K3 uses none of the overridden names, so this only
    shows that installing them breaks nothing (referee r1 finding 15).
- **C3 the charts and their ceilings** (synthetic).
  - (a) L-II chart at u_vt in {0, 0.25, 0.5, 0.75, 1 - 1e-9, 1, 1.5}: every value exists, is negative and at most vt_ceil
    in modulus, and the largest reaches vt_ceil (1 - 1e-7); the mpmath chart equals the double one to 1e-12; y_t^PS at
    vt_ceil equals sqrt(4 pi) to 1e-12, and vt_ceil < vt_EW (1 - 1e-9).
  - (b) vt < 0: all eight branches exist at 2000 of 2000 synthetic points (m_1 from 1e-7 eV, random u_vt); the mpmath
    reconstruction exists and stays within vt_ceil at 40 of 40.
  - (c) L-II+ chart (vt > 0): at 2000 synthetic points, every branch exists at the chart points and no chart value exceeds
    min(vt_ceil, w_BAU sigma_1^2/4); where w_BAU sigma_1^2/4 < vt_ceil no branch exists at w_BAU sigma_1^2/4 (1 + 1e-6);
    at least 100 points of each kind.
  - (d) Round trips |w_L| <-> |vt| <-> sin^2 theta <-> tan theta <-> y_t^PS <-> mu_Phi/(kappa_L w_d) and
    vt = -w_BAU (w_L/w_d)^2 = -w_L^2/(2 w_BAU) to 1e-12 (1000 values); y_t^PS = 1 at the RV-YT1 threshold to 1e-12;
    w_d = 2 M_WR/g_R = sqrt2 w_BAU to 1e-15.
  - (e) Inside worker processes, each job installs its chart (L, U or Y: VT_HI and, for U, the wrapped vt_chart and
    _vt_mp), one M_Delta configuration with f = 1, its cap and the seeds, keeps the eight classes of its sign (V6-L: its
    eight branch classes), and the frozen state is restored afterwards.
  - (f) V6-L chart (complex vt) at 2000 synthetic points (one at u_vt = 1): |vt| <= vt_ceil (1 + 1e-12), all eight
    branches exist at every chart point (arg vt in the existence window), and the mpmath chart equals the double one to
    1e-12 (40 points).
  - (g) L-II-U chart at 2000 synthetic points (a random u_vt and u_vt = 1 - 1e-9 at each): more than 100 points have a
    chart value; at each of them all eight branches exist, no chart value exceeds the edge
    min(vt_ceil, 24.75 w_BAU sigma_1^2 (1 - 1e-9)) (1 + 1e-12), no branch is TUNED, and the edge is reached to 1e-7; the
    mpmath chart equals the double one to 1e-12, and the mpmath reconstruction exists untuned at 40 of 40.
  - (h) L-II-Y chart at u_vt in {0, 0.5, 1 - 1e-9, 1, 1.5}: every value exists and is at most vt_yt1, the largest reaches
    it to 1e-7, y_t^PS <= 1 at all of them, y_t^PS = 1 at vt_yt1 to 1e-12, and the mpmath chart equals the double one
    to 1e-12.
- **C4 inheritance.** The 31 recorded strict passes of T0-P(real) in Test BAU run 1 (both signs) and, per history, 12
  seeded random accepted recorded exact points (and up to 2 random non-accepted ones; the run-1 records of T0-P(real)
  contain none), re-evaluated in worker processes through the wrapper with the M_Delta band and Test BAU's chart
  restored (the other overrides installed): every recorded exact field
  (R edges, sequential and core values, R_c, R_c_ph, heavy masses, |vt|, Delta, m_1, Sigma, m_bb, the DL2 integral) to
  1e-9 relative, the integers, flags and lists (acceptance, existence, HIERARCHICAL, DL2, configurations, dominant,
  staged, tail and relevant states, overlap counts) exactly, and the recorded fast objectives (J_fast, J_fast_pass,
  R_fast_central) to 1e-9. No doublet quantity is computed.
- **C5 synthetic end-to-end, and the label logic.**
  - (a) The sixteen jobs at sizes (8, 2, 2, 2, 1) on the synthetic texture of rule 4, through the job runner of
    baul_common.py in the worker pool, then the labels (the own, union and pooled ones), the verdict line and card F-L
    (synthetic texture and u_vt): no
    job fails; each job scans exactly the eight classes of its sign with the seeds of rule 4, installs its chart, one
    configuration with f = 1 and its cap; every exact point has the card's sign (0 for V6-L), |vt| within its chart
    ceiling (1 + 1e-12) and its doublet record, and no accepted point of L-II-U is TUNED; card F-L returns a row for
    every recorded vt < 0 strict pass and writes no recorded vt; the verdict line assembles; the worker state is
    restored afterwards.
  - (b) The label logic on hand-made exact records (referee r1 finding 14, r2 findings 1-3, 5 and 8; 24 cases):
    EW-DOMINATED true (every strict sin^2 theta > 1/2) and false (a mixed PASS); CEILING true and false; TUNE-EDGE true
    (every strict Delta > 9) and false, and the count of strict passes with Delta <= 5; MARGINAL over two PASS histories
    (both marginal: true; one not: false); RV-YT1 with passes only at y_t^PS > 1 (THEORY-LIMITED, "yt" first, no
    "near-miss") and with a pass at y_t^PS <= 1 (PASS); the L-II union (a strict pass only in L-II-U makes it PASS; a
    strict pass only in L-II-Y makes it and RV-YT1 PASS; FAIL and EMPTY components give FAIL); RV-YT1 of the union
    (passes only at y_t^PS > 1 give THEORY-LIMITED with "yt" first); the pooled labels (V3-L's PASS through the L-II
    union with its own label recorded; V6-L's PASS through L-II+ alone); the doublet-content label, its parity (P,
    P o Z2^L, both) and its flags (the giving card's; under both, the common ones); best R_pass (min(R_lo, 2 R_core_lo);
    DL2, TUNED and non-hierarchical points excluded); the F-L counts with a non-reproduced and a not-evaluated row;
    V6-L's strict record (|vt| and arg vt, no signed vt).

## 5. Expectations (priors, the author's, written after reading Test BAU run 1; sec. 0.3)

| outcome | prior |
|---|---|
| L-II (X-parity P): PASS | 30 % |
|   EW-DOMINATED, given PASS | 90 % |
|   CEILING, given PASS | 60 % |
|   H2 only, given PASS | 80 % |
| L-II: FINE-TUNED-ONLY | 15 % |
| L-II: THEORY-LIMITED or SEARCH-LIMITED | 35 % |
| L-II: FAIL | 20 % |
| L-II+ (X-parity P o Z2^L): PASS | 85 % |
| doublet content (either parity): PASS | 88 % |
| V6-L (option 1, pooled with the L-II union and L-II+): PASS | 90 % |
| RV-YT1 removes every strict pass of L-II | 60 % |

(Revised before the freeze from the brief's PASS 45 % and FINE-TUNED-ONLY 10 %, because the builder's synthetic runs
showed that TUNED is common for vt < 0: Delta > 10 at 66 % of synthetic branch points, secs. 0.3 and 1.8. Revised again
after referee round 1, which made L-II+ a co-decisive card (sec. 1.2) and added L-II-U, L-II-Y and the CEILING flag;
V6-L's prior was raised after round 2, because its pooled label contains the L-II union and L-II+ and so cannot be worse
than the doublet content's.)

## 6. What the outcomes mean

- **Doublet content PASS** (L-II or L-II+ PASS). T0 makes the baryon asymmetry in the minimal doublet content under the
  X-parity recorded with the label: given that declaration, the triplet is not needed.
- **L-II PASS.** T0 makes the baryon asymmetry under the X-parity P, with the sign it gives (vt < 0, the type II
  opposing the type I). The strict passes found span the reported sin^2 theta range: the range is shaped by the search
  and the ceiling, and it is not an allowed region (referee r1 finding 17). EW-DOMINATED means that the light Higgs is
  mostly the X_L doublet at every strict pass; any sizeable X_L share already changes Test M's one-doublet matching
  (S1 B1), so for option 1 the reported sin^2 theta range matters whatever the flag; for option 2 it is a statement
  about mu_Phi. Every pass has y_t^PS(m_R) <= sqrt(4 pi) by the ceiling. A CEILING PASS rests on points with
  |vt| >= 0.9 vt_ceil (y_t^PS >= 1.35): the bidoublet top Yukawa then has a one-loop Landau pole below Mbar_Pl for
  y_t^PS(m_R) >~ 1.2-1.5, and below Lambda = 1.35e15 GeV for y_t^PS(m_R) >~ 1.9-2.35 (indicative, sec. 1.4; see the
  y_t^PS bins; referee r2 finding 4), and the trilinear must be a few kappa_L w_d (tan theta/sqrt2 >= 1.96 there, 5.4
  at the ceiling, sec. 1.3); such a PASS does not support option 1, for which RV-YT1 is the relevant label. A
  TUNE-EDGE PASS rests on points at the tuning tolerance: at every strict pass the type-I and type-II terms cancel to
  about 10 % in the sigma_1 direction (Delta > 9); the number of strict passes with Delta <= 5 says whether any pass
  has a margin (referee r2 finding 3). If RV-YT1 removes every strict pass, the strict passes
  found need a bidoublet top Yukawa between 1 and sqrt(4 pi) at m_R; L-II-Y searched the y_t^PS <= 1 region on its own
  (variant sizes), but no search diagnostic certifies the absence of passes there (referee r1 finding 3). A MARGINAL
  PASS says the same with no margin for the neglected effects of Test BAU sec. 1.7.
- **L-II+ PASS.** T0 makes the baryon asymmetry under the X-parity P o Z2^L (mu_Phi imaginary in the canonical
  convention), with vt > 0 (the type II adding to the type I). The X-parity is a declared discrete input: the
  construction does not fix it (sec. 1.1). Its sin^2 theta range and its sub-flags read as for L-II.
- **L-II+ not PASS.** For vt > 0 the ceiling min(vt_ceil, w_BAU sigma_1^2/4) is almost always the existence edge, so
  L-II+ differs from Test BAU's vt > 0 half of T0-P(real) (which passed in both histories) mainly by the vertex f = 1 and
  the seeds: a non-PASS points to the vertex or to the search, not to the ceiling (referee r1 finding 11).
- **L-II FAIL with L-II+ PASS.** The doublet content passes only under the X-parity P o Z2^L, a declared discrete input.
- **L-II PASS with L-II+ not PASS.** The doublet content passes only under the X-parity P, a declared discrete input.
- **Both FAIL.** A structural conflict: under the declared minimal doublet content T0 cannot make the baryon asymmetry
  under either X-parity in either history, so the cosmology needs the triplet content (Test BAU's pass), which both
  dynamics routes lack. The doublet routes would need another Dirac texture, a non-minimal completion (c_M != 0; option
  1's triplets with kappa_T != 0, i.e. V6-L's complex vt) or another history. A clean negative for T0 in the minimal
  doublet content, not for the construction.
- **L-II FINE-TUNED-ONLY.** The doublet type II of L-II makes the asymmetry only by cancelling the type-I term (TUNED) or
  with non-hierarchical states. The search is driven to the chart ceiling, where TUNED binds hardest, and no search
  diagnostic applies to FINE-TUNED-ONLY; the sub-scans L-II-U (every point untuned) and L-II-Y are part of L-II's
  union, so the label means that no scan found an untuned hierarchical pass, and the best R_pass (sec. 3) says how
  close they came. A search outcome, not a certificate (referee r1 finding 3).
- **THEORY-LIMITED / SEARCH-LIMITED.** Recorded with the reasons or the diagnostic that limits the decision.
- **V-capG.** Its label is pooled with the L-II union, so it is never worse; a better label says the doublet result
  depends on the heavy-mass cap, which the doublet content does not fix; the doubled cap's upper region is at the edge of
  the dimension-five description (sec. 1.4).
- **V3-L.** Pooled with the L-II union: a better label says the oscillation angles matter (as Test BAU's V3).
- **V4-L.** The ordering (as Test BAU's V4), with its own label: without sub-scans the TUNED search bias that L-II-U
  removes for L-II remains, so a FINE-TUNED-ONLY V4-L is not certified (referee r2 finding 2).
- **V6-L (option 1, Test M's content).** With Test M's triplets vt is generically complex with an O(1) phase at the
  renormalisable level (sec. 1.3), so V6-L is option 1's card; L-II covers option 1 only with kappa_T = 0 declared. Its
  label is pooled with the L-II union and L-II+ (sec. 2), so it is never worse than the doublet-content label; a better
  label says that the pass needs the complex phase that option 1's triplet content supplies. It is printed as "option 1
  (Test M content)" and does not enter the doublet-content label. The phase window closes near the ceiling (sec. 2), so
  complex phases are reachable mainly at small |vt| and V6-L near the ceiling is almost L-II; the strict records carry
  their source card, so a V6-L PASS that rests only on L-II or L-II+ points says nothing beyond the doublet content.
  The EW-DOMINATED, CEILING and TUNE-EDGE readings above apply to option 1 in full.
- **F-L.** Whether Test BAU's recorded vt < 0 passes survive the doublet's ceiling and vertex under the X-parity P (L-II):
  a determination on recorded points, not a search. Its L-II pass means inside the L-II domain (|vt| <= vt_ceil) and
  passing.
- **What a PASS does not establish.** The stability of the one-sided vacuum with a large trilinear: Test LR's LR.2
  established it with mu_Phi = 0, and its stability against charge- and colour-breaking directions with mu_Phi of a few
  kappa_L w_d has not been checked (referee r1 finding 4). Nor does it establish perturbativity above m_R (the ceiling is
  a bound at m_R), or an origin for the X-parity or for mu_Phi.
- In every case: the mechanism is PS-generic; the result is conditional on T0, S_u = +1, reading N, the two declared
  histories, the declared minimal doublet content and the X-parity of each card, and it says nothing about the fibre.

## 7. Scripts, outputs, budget

- SR/scripts/baul_common.py: pins, start-up, development guards, the doublet rules (the charts with the untuned edge, the
  vertex wrapper, the per-point quantities), the run-time overrides and their restore, the job runner, the labels
  (RV-YT1, the L-II union, the pooled labels, the doublet-content label, EW-DOMINATED, CEILING, TUNE-EDGE, best
  R_pass), the verdict line and card F-L.
- SR/scripts/baul_controls.py: C0-C5 -> SR/results/baul_controls_runN_output.txt, baul_controls.json,
  baul_controls_runN.json.
- SR/scripts/baul_run.py: the cards -> SR/results/baul_run_runN_output.txt, baul_run.json, baul_run_runN.json and
  baul_run_runN_checkpoint.jsonl (one line per finished job, failed jobs included).
- Record layout of baul_run_runN.json: "jobs" and "job_keys" with the sixteen keys 'L-II|H1', 'L-II|H2', 'L-II+|H1',
  'L-II+|H2', 'V3-L|H1', 'V3-L|H2', 'V4-L|H1', 'V4-L|H2', 'V-capG|H1', 'V-capG|H2', 'V6-L|H1', 'V6-L|H2', 'L-II-U|H1',
  'L-II-U|H2', 'L-II-Y|H1', 'L-II-Y|H2' (each with summary, extra, stats and the exact points, every exact point with
  its "doublet" record); "verdict" (every card's own labels, with its strict passes under "strict_records"; 'L-II
  union', 'V3-L pooled', 'V-capG pooled' and 'V6-L pooled', with their components' own labels under "components" and
  their strict passes, each with its source card, under "strict_records"; 'doublet content' with its flags; 'bests');
  "card_FL" (rows with the flags strict_L, passes_L, passes_yt1, and counts); "constants"; "verdict_line". Test S reads
  its set (a) from verdict['L-II union']['strict_records'] (the strict passes of L-II, L-II-U and L-II-Y, each with its
  card) and verdict['L-II+']['strict_records'], and from the F-L rows with strict_L.
- Pool of 8 worker processes (tables; the sixteen jobs, longest first); card F-L in the main process.
- Budget (estimates, not rules; NOTES/build_report.txt secs. 6, 8, 9 and 10): controls ~13-20 min (dry runs 4 and 5:
  1192 s with other sessions loading the CPU and 746 s with less load; C5's sixteen tiny jobs 846 s and 414 s); the run
  ~45-60 min wall (up to ~100 min if other sessions load the CPU; tables ~5 min), ~4-6 h CPU. The eight primary-size
  jobs (L-II, L-II+, V-capG and V6-L in H1 and H2; H1 ~1100-1600 s, H2 ~800-1100 s each) set the critical path; the eight
  variant-size jobs (V3-L, V4-L, L-II-U and L-II-Y) take ~550-800 s each, V3-L about twice that.

(Results follow below; nothing above this line was edited after the run.)

## Results (run 1, 30 September 2026)

### Verdict under the frozen rules

**Doublet content (the cone): PASS under both X-parity declarations. L-II (X-parity P, vt < 0; the union with L-II-U and
L-II-Y) PASS [H1 PASS, H2 PASS]; L-II+ (X-parity P o Z2^L, vt > 0) PASS [H1 PASS, H2 PASS]. No sub-flag is set (not
MARGINAL, not EW-DOMINATED, not CEILING, not TUNE-EDGE). RV-YT1 PASS [H1, H2]; RV-HIER10, RV-TUNE100 and RV-SEQ agree.
Option 1 (V6-L pooled with the L-II union and L-II+): PASS.** The full verdict line is printed below.

- The run: controls C0-C5 ALL PASS (baul_controls run 1, 22:07-22:23); baul_run run 1, 22:24-23:28 (3834 s, pool of 8),
  16 jobs, none failed; envelope fallbacks 0 at every exact point. No code or text above the marker changed after the
  freeze (prefix sha256 9d02702f...11fb, frozen 22:07); no deviations.
- **L-II union, H1: 6 strict passes, all from the sub-scans** (L-II-U 5, L-II-Y 1). L-II's own H1 label is FINE-TUNED-ONLY:
  its polish went to the chart ceiling, where TUNED binds hardest, as referee round 1 (finding 3) expected. The H1 strict
  passes have sin^2 theta = 0.25-0.51 (2 of 6 above 1/2), y_t^PS(m_R) = 0.53-0.66, Delta = 2.0-7.0 (3 of 6 at or below 5),
  |vt| = 6.5e-11 to 1.3e-10 GeV (w_L = 124-176 GeV), classes 1-3, the dominant state at 4.3e12-1.04e13 GeV with
  z_start = 1.23-3.
- **L-II union, H2: 24 strict passes** (L-II 9, L-II-U 9, L-II-Y 6): sin^2 theta = 0.36-0.98 (17 above 1/2),
  y_t^PS = 0.57-3.55 (13 at or below 1, 11 above 2: those sit at the ceiling), Delta = 1.56-9.14 (21 at or below 5, 2 above
  9), the dominant state at 2.5e12-3.0e12 GeV with z_start = 2.5-3.
- **L-II+, H1: 3 strict passes; H2: 15.** All have Delta = 1 (the type II adds to the type I), sin^2 theta = 0.13-0.38,
  y_t^PS = 0.49-0.58, |vt| = 3.4e-11 to 9.7e-11 GeV; the dominant state at 9.2e12-1.04e13 GeV (H1) and 3.0e12 GeV (H2).
- **Best R_pass** (min(R_lo, 2 R_core_lo) over accepted, non-DL2, hierarchical, untuned points of the L-II union): 22.5 in H1
  and 35 in H2, both reached at points with y_t^PS <= 1. The strict passes are therefore well above the pass threshold
  (MARGINAL, R_lo < 3 R_thr, is off).
- **Card F-L** (Test BAU run 1's 7 strict passes with vt < 0, all H2 class 2, re-evaluated with f = 1 under the doublet
  rules; reproduction deviation 0 for all 7): 1 lies inside the L-II domain (|vt| = 1.93e-10 GeV, sin^2 theta = 0.753) and
  passes strictly (R_lo 1.68, Delta 1.81). The other 6 have |vt| = 3.4e-10 GeV (1 row) or 5.0e-10 GeV (5 rows), beyond the
  electroweak edge (w_L > v): they exist only in the triplet content. All 7 pass with f = 1 in Test BAU's own chart.
- **Variants.** V3-L (angles free) pooled PASS (its own label: H1 FINE-TUNED-ONLY, H2 PASS with 5 strict passes at the
  ceiling). V4-L (inverted ordering) PASS [H1 FINE-TUNED-ONLY, H2 PASS] with EW-DOMINATED and CEILING: its 3 strict passes
  (H2) all sit at the ceiling (y_t^PS = 3.545) and have Sigma m_nu = 125-134 meV; its RV-YT1 label is THEORY-LIMITED. V-capG
  (doubled cap) pooled PASS (own: H1 FINE-TUNED-ONLY, H2 PASS). V6-L (option 1) pooled PASS; its own label is H1
  FINE-TUNED-ONLY, H2 PASS with 10 strict passes at arg vt = 2.17-4.07 rad.
- Against the priors (sec. 5): the doublet content's PASS had 88 % and L-II+'s 85 %; L-II's PASS had only 30 %, with "H2
  only" at 80 %, EW-DOMINATED at 90 % and CEILING at 60 % given a PASS, and "RV-YT1 removes every strict pass" at 60 %. All
  five of those expectations failed: the sub-scans found untuned, perturbative passes in both histories.

### Reading (sec. 6)

- **The triplet content is not needed.** T0 (M_nuD = M_u at m_R, S_u = +1) makes the baryon asymmetry in the minimal
  doublet content under either X-parity declaration, in both declared histories. The structural conflict that the scoping
  raised (both remaining dynamics routes forbid the triplets that Test BAU's pass used) does not arise.
- **Even with the sign that the X-parity P forces** (vt < 0: the doublet type II opposes the type-I term), untuned,
  hierarchical passes exist with a perturbative bidoublet top Yukawa: in H1 y_t^PS(m_R) <= 0.66 and the X_L share of the
  light Higgs is 25-51 %. The unrestricted L-II search alone would have reported FINE-TUNED-ONLY in H1; the certified H1
  pass comes from the sub-scans that referee round 1 asked for.
- **Under P o Z2^L** (vt > 0, the type II adding to the type I) the passes have Delta = 1 and an X_L share of 13-38 %.
- **The price in the doublet content** is a sizeable left-doublet vev: w_L = 89-176 GeV at the H1 strict passes of both
  cards, i.e. an X_L share of 13-51 % of the light Higgs, induced by a trilinear mu_Phi = (0.28-0.73) kappa_L w_d
  (tan theta/sqrt2). For option 1 any such share changes Test M's one-doublet matching (S1 B1); for option 2 it is a
  declared soft breaking of the cone's Z2^L.
- **Card F-L:** six of the seven vt < 0 strict passes of Test BAU run 1 needed a type-II term larger than the electroweak
  scale allows in the doublet content; one survives the edge and the vertex change.
- **What the PASS does not establish** (sec. 6): the stability of the one-sided vacuum with such a trilinear (Test LR
  established it with mu_Phi = 0), perturbativity above m_R, and an origin for the X-parity or for mu_Phi.

### Caveats that bound the PASS (read before citing it)

1. **Tail-boundary concentration**, as in Test BAU: the search drives the producing state to the largest non-tail mass.
   In H2 every strict pass of both cards has z_start between 2.5 and 3 (L-II+: all at 3.0), and in H1 the dominant state
   sits at z_start = 1.23-3. The frozen tail rule idealises an exponential sensitivity to T_start, and the edge points are
   the most sensitive to it; interior strict passes exist in H1 (z_start = 1.23).
2. **Declared inputs.** The X-parity of each card (the construction fixes P^2 = -1 on fermions, not P^2 on X); the minimal
   doublet content (c_M = 0, no complex dimension-five scalar operator linear in X_L, no (1,1,3)/(1,3,1) triplets); Test
   BAU's heavy-mass cap; the EFT vertex f = 1; the two histories.
3. **The ceiling points.** 11 of the 24 H2 strict passes of the L-II union sit at the ceiling (y_t^PS = 3.545), where the
   bidoublet top Yukawa has an indicative one-loop Landau pole below Lambda. The H1 passes, and 13 of the H2 passes, have
   y_t^PS <= 1, so no label rests on the ceiling points (CEILING is off).
4. **Neglected effects** of Test BAU sec. 1.7 (spectator processes, Delta L = 1 scatterings, running between m_R and M_i)
   are not in R_lo; Test BAU's factor-3 margin applies to the FAIL side only.

### Neutrino ranges of the strict passes (NuFIT-central angles, normal ordering)

- L-II union: H1 m_1 2.5-16.8 meV, Sigma m_nu 61.7-88.7 meV, m_bb 0.32-16.8 meV; H2 m_1 1.7-23 meV, Sigma m_nu 60.7-103 meV,
  m_bb 1.05-22.5 meV.
- L-II+: H1 m_1 6.3-6.9 meV, Sigma m_nu 67.5-68.5 meV, m_bb 2.0-2.8 meV; H2 m_1 4.8-23 meV, Sigma m_nu 65-103 meV, m_bb
  0.86-13 meV.
- These span most of the normal-ordering window, as in Test BAU; strict passes with Sigma m_nu below DIP's D2 value
  (64.2 meV) exist in the L-II union (both histories), not in L-II+. Not sharp predictions.

### Verdict line and run record

```
Test BAU-L: doublet content (cone) PASS under both ; L-II (X-parity P, with L-II-U and L-II-Y) PASS [H1 PASS, H2 PASS] ; L-II+ (X-parity P o Z2^L) PASS [H1 PASS, H2 PASS] ; strict ranges L-II H1 m1 [2.52, 16.8] meV Sigma [61.7, 88.7] meV mbb [0.322, 16.8] meV sin2 [0.252308, 0.513521] y_t [0.5305, 0.6577] tan [0.5809, 1.027] Delta [2.01439961, 7.03524569] (Delta <= 5: 3 of 6), H2 m1 [1.74, 23] meV Sigma [60.7, 103] meV mbb [1.05, 22.5] meV sin2 [0.355731, 0.983252] y_t [0.5715, 3.545] tan [0.7431, 7.662] Delta [1.55863438, 9.14391405] (Delta <= 5: 21 of 24) ; strict ranges L-II+ H1 m1 [6.3, 6.88] meV Sigma [67.5, 68.5] meV mbb [2.03, 2.8] meV sin2 [0.131698, 0.346492] y_t [0.4923, 0.5675] tan [0.3895, 0.7281] Delta [1, 1] (Delta <= 5: 3 of 3), H2 m1 [4.78, 23] meV Sigma [65, 103] meV mbb [0.858, 13] meV sin2 [0.180243, 0.379967] y_t [0.5067, 0.5826] tan [0.4689, 0.7828] Delta [1, 1] (Delta <= 5: 15 of 15) ; RV-YT1 (y_t <= 1 points of the L-II union) PASS [H1 PASS, H2 PASS] ; RV-HIER10 PASS, RV-TUNE100 PASS, RV-SEQ PASS ; best R_pass (hierarchical untuned, L-II union) H1 22.5 H2 35, y_t <= 1 H1 22.5 H2 35 ; V3-L (+ L-II union) PASS [H1 PASS, H2 PASS] ; V4-L (IO) PASS EW-DOMINATED CEILING [H1 FINE-TUNED-ONLY, H2 PASS] ; V-capG (+ L-II union) PASS [H1 PASS, H2 PASS] ; option 1 (Test M content) V6-L (+ L-II union + L-II+) PASS [H1 PASS, H2 PASS] ; F-L: {'n': 7, 'not_reproduced': 0, 'not_evaluated': 0, 'inside_edge': 1, 'inside_L': 1, 'passes': 1, 'strict': 1, 'passes_RV_YT1': 1}
```

- Frozen prefix sha256 1ac71075bad30068f79052ccf57fb20816e229fb743f3dc32881ce1a071df50f; scripts baul_common.py 096c531e...,
  baul_controls.py ed961544..., baul_run.py 506ed950... (the Test BAU scripts and bau_run_run1.json matched their pins).
- Logs and records: SR/results/baul_controls_run1_output.txt, baul_controls_run1.json; baul_run_run1_output.txt,
  baul_run_run1.json (= baul_run.json), baul_run_run1_checkpoint.jsonl. Run elapsed 3834 s, pool of 8.

### Controls (run 1)

| control | pass | key numbers |
|---|---|---|
| C0 | True | prefix, Test BAU prefix and scripts, bau_run_run1.json: MATCH; typed constants to <= 4e-16; 256 scan seeds disjoint from Test BAU, BAU-E, BAU-S, BAU-D |
| C1 | True | Schur complement vs mhat with vt = -w_L^2/(2 w_BAU): 7.4e-15 (the + sign misses); operator route 2.6e-14; invariances 1.4e-13; (d) the construction's Pin lift P^2 = -1 on spinors, and the sign rule for the four (P^2_F, P^2_X) cases to <= 6.4e-14 |
| C2 | True | the f = 1 wrapper equals the frozen vertex (0); the bracket without the M_Delta axis (0); static audit exact |
| C3 | True | charts of L-II, L-II+, V6-L, L-II-U, L-II-Y reach and respect their edges; round trips 5.8e-13 |
| C4 | True | 55 recorded run-1 exact points reproduced through the wrapper: max rel dev 0 |
| C5 | True | synthetic end-to-end (16 jobs, none failed); label logic 24 of 24 cases |

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| L-II (X-parity P): PASS | 30 % | **PASS** [H1 PASS, H2 PASS] (union with L-II-U and L-II-Y) |
| EW-DOMINATED / CEILING / H2 only, given PASS | 90 / 60 / 80 % | **none** of the three |
| L-II FINE-TUNED-ONLY / THEORY- or SEARCH-LIMITED / FAIL | 15 / 35 / 20 % | no (L-II's own H1 label is FINE-TUNED-ONLY) |
| L-II+ (X-parity P o Z2^L): PASS | 85 % | **PASS** [H1 PASS, H2 PASS] |
| doublet content (either parity): PASS | 88 % | **PASS under both** |
| V6-L (option 1, pooled): PASS | 90 % | **PASS** |
| RV-YT1 removes every strict pass of L-II | 60 % | **no** (RV-YT1 PASS in both histories) |
