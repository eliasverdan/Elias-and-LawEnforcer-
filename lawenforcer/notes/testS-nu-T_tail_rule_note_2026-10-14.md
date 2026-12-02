# Test S-nu-T: does Test S-nu's OVERLAP survive a stricter tail rule? -- protocol (14 October 2026)

*Written by the builder from the scoping note NOTES/SCOPING.txt, after Test S-nu
(SR/RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md, frozen e49ee447..., run 1 13 Oct: OVERLAP, P_U SUPERSELECTED;
its "Observations" item 2 and the correction of 14 Oct below its results); the builder's draft is
NOTES/protocol_draft_v1.txt. Decisions are marked [decision Dn]; NOTES/build_report.txt lists them with their
alternatives and costs. The orchestrator applied them on the author's instruction ("Full run"): the builder's proposals
throughout, with the recorded threshold z_tail = 1 in stage B as well as stage A (D2); the priors (sec. 5) are the
orchestrator's (draft v2, NOTES/protocol_draft_v2.txt). Draft v2 was then refereed (NOTES/referee_report.txt: FREEZE
AFTER FIXES). Every finding was adopted, with the dispositions in NOTES/referee_disposition.txt (written by the
orchestrator); among them D4 and D14 changed (grid point 2 added to the re-search, referee M2). The builder implemented
the fixes in the scripts and in this text (draft v3, made from v2 by NOTES/make_draft_v3.py); "(referee M2)" and the
like mark the places. Frozen. At the freeze this text is copied to SR/RESULTS_2026-10-14_testS-nu-T_tail_rule.md
and frozen at the prefix sha256 recorded below the marker and in tst_common.EXPECTED_SHA. Everything above the marker
line at the end is frozen at the freeze; results are appended below it, verdict first, deviations recorded there.
SR = spectral_route_2026-09/, NOTES = SR/notes/test_s_nu_tail_2026-10-14/.*

## 0. Question, status and rules

### 0.1 The question

- **Why.** Test S-nu's OVERLAP is carried by 17 cell-consistent entries (grid points 3-7) and 25 converged strict fixed
  points (M* = 1.03e13-2.36e13 GeV) with sigma >= sigma_hi, all of card L-II-U (X-parity P) except one L-II+ cell entry
  (P o Z2^L). Its Observation 2: their producing state sits at Test BAU's tail edge z_start = M/T_c = 3, where Test
  BAU-L's search polishes (Test BAU-L caveat 1); the margin at that edge is inherited and untested.
- **What the record already settles (sec. 1.4, computed before the freeze from published numbers only).** At its own
  W_R mass every cell carrier has its producer at z_start = 3.0000, but 21 of the 25 fixed-point carriers have it at
  z_start = 2.063-2.832 (interior; the other four at 2.95-2.98). Since the tail threshold enters the frozen evaluator
  only through the tail set, the OVERLAP survives the threshold 2.9 (the edge of Test BAU caveat 1's interior count) and
  3/1.4 (the builder's reading of the classification at the cold edge of H1's band, not a rule in Test BAU's text)
  without a new evaluation (referee N1, N2). It is not settled at Test BAU-E's thresholds 2 and 1, at which every
  carrier's producer becomes a tail stage.
- **Q1 (decisive).** With Test BAU's tail threshold lowered from 3 to z_tail = 2 (Test BAU-E's E1-2: no stage with
  z_start > 2 may carry a pass), is there an L1-consistent strict pass with sigma >= sigma_hi, among the strict passes that
  Test BAU-L's search finds at Test S-nu's grid points 2-7 and their exact fixed points, or among Test S-nu's carriers?
- **Q2 (recorded).** Are the 42 carriers themselves still strict passes at z_tail = 2.9, 3/1.4, 2 and 1, and with the
  histories' starting temperatures moved by x/2 to x2 (the tail classification held, Test BAU-E's E2)?
- **The test.** Stage R0 (grid point 3 at z_tail = 3 reproduces Test S-nu run 1); stage A (the carriers re-evaluated at
  every threshold and temperature; the z_tail = 3 column must reproduce the record); stage B (Test S-nu's grid stage at
  grid points 2-7 with z_tail = 2, and z_tail = 1 recorded); the decisive stage (Test S-nu's cells, sigma and fixed-point
  search, every evaluation at the threshold; Test S's label rule on the union). EDGE-ROBUST iff the union is OVERLAP or
  FULL at z_tail = 2.
- **What the run can decide.** The tail rule changes no spectrum, no W_R mass and no sigma, so Test S-nu's fact (v) and
  its fixed-point thresholds (its sec. 1.6) hold unchanged: an L1-consistent strict pass in the cell of grid point 4-7
  always has sigma >= sigma_hi, one in the cell of grid point 3 almost always (band (1.90, 6.60]), one in the cell of
  grid point 2 for some spectra (band (0.81, 2.82]: when M_eff^2/sum M^2 <~ 0.62, referee M2), and a converged strict
  fixed point always when M* <= 2.407e13 GeV, possibly up to 2.969e13 GeV, never above. So the head is decided by
  whether strict passes of the stricter rule exist and are L1-consistent below about 2.4e13 GeV (possibly up to
  3.0e13 GeV); the leptogenesis search under the stricter rule, not the sigma arithmetic, is what the run measures.

### 0.2 Not blind

- **The author** designed the question after Test S-nu's results, which publish the carriers, their spectra, their W_R
  masses, their sigma and the Observation that their producer sits at the tail edge.
- **The builder** read: Test S-nu's protocol and results (all); Test BAU's protocol secs. 0.4-3 and results (caveat 1 and
  the Test BAU-E summary); Test BAU-E's protocol and results (all); Test BAU-L's protocol secs. 1.5-3 and results (caveat
  1); the code of bau_common.py (the tail rule, the evaluators, the pass rule, the scan), baul_common.py (install, restore,
  run_l_job, job specs), tsn_common.py and tsn_run.py (all), tsn_controls.py (all), bau_edge_common.py and
  bau_edge_controls.py (Test BAU-E's override pattern). Records: the structure of Test S-nu run 1's record; its carriers'
  published fields (spectrum, W_R mass, sigma, chart point, R_lo, R_core_lo, Delta, y_t^PS, strictness); the per-job
  seconds of its log (budget); the per-start-point summary of its fixed-point rows (statuses, M* ranges); the structure
  of its checkpoint (no per-stage contribution of any carrier was read); Test S-nu's synthetic dry runs 14 and 15
  (structure, synthetic carriers).
- **Computed by the builder before the freeze** (NOTES/builder_scratch/, logs kept):
  1. carriers_extract.py: the carrier list from the record (published fields);
  2. carriers_z.py: z_start = M_i/T_c of every state of every carrier at its own W_R mass, and the tail sets at
     z_tail = 3, 2.9, 3/1.4, 2, 1 (arithmetic on published spectra; sec. 1.4);
  3. a check that DIP's running at M_k reproduces Test S-nu's typed grid inputs bit for bit (grid points 0, 3, 7);
  4. development runs (secs. 6 and 10 of the build report): tst_controls.py with TST_DRY=1, whose control T3
     re-evaluates the 42 recorded carriers at the frozen rule (z_tail = 3, x = 1) and reproduces Test S-nu's published
     numbers exactly, their sigma included (the one evaluation of T0 spectra before the freeze; no new number; it also
     prints the dominant state's z_start at each carrier's W_R mass under the frozen rule: cells 2.999977-3.000000, fixed
     points 2.063484-2.975240, as sec. 1.4);
     tst_run.py with TST_DRY=1 TST_SYNTH=1 on Test BAU-L's synthetic texture (synthetic carriers from Test S-nu's
     synthetic dry run 14, synthetic pins).
- **The builder's expectation [I]** (stated in the scoping note, not computed): EDGE-ROBUST at z_tail = 2 is likely (the
  7 fixed-point carriers at z_start = 2.063-2.104 have R_lo 4.3-5.6); the carriers themselves will mostly fail at
  z_tail <= 2 (their producer becomes tail); z_tail = 1 is open.
- **The orchestrator** (who applied the decisions and wrote the priors) wrote Test S-nu's results, including its
  Observation 2, and on 14 Oct appended the correction below them from the builder's sec. 1.4 (arithmetic on published
  spectra). It read the scoping note, this draft, the build report, the builder's carriers_z output and the
  development logs' verdict lines; it saw no evaluation of a T0 spectrum under a varied tail rule or temperature. It
  wrote the dispositions of the referee's findings (NOTES/referee_disposition.txt) and the freeze script
  NOTES/freeze_tst.py, which copies the final draft to the protocol's path, sets the status sentence and prints the
  prefix sha256 (referee Q7 (iv)).
- **The referee** (NOTES/referee_report.txt, sec. 4; its scripts and outputs copied to NOTES/referee_scratch/; referee
  Q7 (iii)) read: draft v2 and its diff against v1, make_draft_v2.py, the build report, the scoping note, the start-here
  apply script, freeze_tst.py and the builder's scratch (all); the development logs (controls runs 1-7: headers, T1, T3,
  T4, T5, S2T and summaries, and controls run 7's T3 record; tst_run runs 2-7: headers and verdict lines, run 3's
  stage-A carrier lines and its jobs' strict z_dom ranges); the three scripts, tsn_common.py and tsn_run.py (all) and
  the relevant parts of bau_common.py, baul_common.py, tss_common.py and bau_run.py; Test S-nu's protocol and results
  (all), Test BAU-E's (all), and Test BAU's tail rule, scan, bracket, pass rule, labels and caveat 1; and, of Test S-nu
  run 1's record, published fields only (per grid point the entries' z_dom, r, link flags and the sigma of consistent
  entries; the fixed-point rows' status, M*, strictness, sigma and spectrum; the step records of the 9 interior-producer
  entries at k0-k2 and of the 3 strict fixed points below their start grid point; the job seconds of grid point 2; no
  per-stage contribution of any carrier). It recomputed the pins of sec. 0.4 (all match) and computed, from published
  fields only and without calling any evaluator: per start grid point the strict fixed points and their M* (k0 8 at
  3.26e13-5.46e13 GeV, k1 13 at 3.02e13-5.64e13, k2 15 at 2.91e13-4.91e13; 74 of 77 at M* >= M_k; the 13 at
  2.407e13 < M* <= 2.969e13 GeV with sigma 0.96-1.94; the best cells k2 1.264, k1 0.572; M_eff^2/sum M^2 of the strict
  fixed points 0.543-0.999); the 3 strict fixed points below their start grid point (M*/M_k = 0.722, 0.786, 0.835: an
  interior producer at z 1.23, and two H2 edge producers whose mass falls with M_WR, z 3.000 -> 2.996 and 2.940); and
  the A2 classification on the published spectra (tail sets unchanged at z_tail 3 / 2.9 / 3/1.4 / 2 / 1 for
  42 / 21 / 7 / 0 / 0 carriers, as sec. 1.4; no classification moves at any factor, the nearest state lying 1.9e-8 below
  z = 3). It ran no evaluation (T0 or synthetic), no leptogenesis, no sigma and neither script.
- **Also disclosed after the referee (Q7 (i), (ii)).** Controls T1 and T4 evaluate synthetic spectra (random Dirac
  masses, Haar V and U) with grid point 3's real inputs at every threshold and factor, not T0 spectra. Control T3 also
  yields each fixed-point carrier's dominant-state index at the frozen rule, a derived quantity not in the record; only
  the ranges of their z_start are printed.
- **The builder, after the referee,** read the report, the dispositions and the referee's scratch outputs; ran the
  development runs of the final code (build report sec. 10; synthetic, except T3's frozen-rule reproduction of the
  carriers); and computed, from the checkpoint of synthetic dry run 3, the producer z_start profile cited in sec. 4
  (synthetic).
- **Not computed before the freeze:** any evaluation of a T0 spectrum at a tail threshold other than 3 or at moved
  starting temperatures; any T0 search with a varied tail rule.

### 0.3 Premises (declared; inherited, not re-tested)

- **Test S-nu** (frozen e49ee447...): its grid (M_k = m_R 1.25^-k) and cells, the inputs at each W_R mass (DIP's running,
  D4), the cap f_max w_k (D3), H2's T_RH scaled with M_WR (D2), sigma at the W_R mass of the leptogenesis with Test S's
  primary chain (D5), the fixed-point search (its sec. 2.6), the grid-short rule (its sec. 3.2), Test S's label rule and
  S1 conditions and the P_U card (read from Test S's records).
- **Test BAU-L** (frozen 9d02702f...): the four cone cards and their X-parities, the f = 1 vertex, the charts and
  ceilings, sizes, seeds and job runner.
- **Test BAU** (frozen 08e76264...): the histories, the staging, the pass predicate (accepted, R_lo >= R_thr,
  R_core,lo >= R_thr/2, not DL2; strict: HIERARCHICAL and not TUNED), the tail rule except its threshold TAIL_Z, the
  neglected effects.
- **Test BAU-E** (frozen 187586a1...): precedent only (its thresholds 2 and 1 and its E2 rule); its scripts are not
  imported.

### 0.4 Pins

| item | sha256 |
|---|---|
| Test BAU protocol prefix (recomputed) | 2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63 |
| Test BAU-L protocol prefix (recomputed) | 1ac71075bad30068f79052ccf57fb20816e229fb743f3dc32881ce1a071df50f |
| Test S protocol prefix (recomputed) | dcc2a728550243b07841246c53ef789eca727adfbaea9d8612c15aad2f766d71 |
| Test S-nu protocol prefix (recomputed) | f62556eb38337cd220961196f4e5cb43f360b2a00202ada664928866a74666c1 |
| SR/scripts/bau_common.py, bau_run.py (imported) | ae0bb13f..., ce055d4a... |
| SR/scripts/baul_common.py (imported) | 80d0ef4b8d426307029fb7673db501b7bf598e93229855f8bc9d6cdfd7984515 |
| SR/scripts/tss_common.py (imported) | 5d07f39107b063e9c6045d82a87764d05fe60f13e03016061c80d537580a1164 |
| SR/scripts/tsn_common.py (imported) | ad653c4c5f652cdcb7bd54227aeee1ea24634c6352d6d5a6a58d665c128c49de |
| SR/scripts/tsn_run.py (imported: decisive_stage) | 5777977dfba8edc49ff5954ba5096ea5d130b08a52bf20bf2fbc291b8bb233fc |
| SR/scripts/dip_common.py, pt_engine.py (imported through tsn_common) | 7e5867a9..., 726a5fa3... |
| SR/scripts/bau_controls.py, baul_run.py, baul_controls.py, tss_run.py, tss_controls.py, tsn_controls.py (recorded) | ea33a0ea..., 506ed950..., ed961544..., 5a11450e..., 042e092f..., c32c4ba9... (full values in tst_common.py) |
| SR/results/tsn_run_run1.json (the carriers) | e02faf09e677add8045eca8cd39393026e3bd5522f503c1ce522a0bffc10932d |
| SR/results/tsn_run_run1_checkpoint.jsonl (R0; the cell carriers' exact points) | cc16fe687eb779ed653d991953359838c24f78b34a81325f1a484ee9404f54d9 |
| SR/results/tsn_controls_run1.json | fb519dd35287e6f621073acb3d8e4d303422bcc8d8ef4ad122b8793f62cb1648 |
| SR/results/tss_run_run1.json, tss_controls_run1.json (P_U card, S1) | d2660f1b..., 904bf7a1... |
| SR/results/dip_run.json (Test BAU's K0) | 78a64d1a6f8032e622e37e7a761008012063d4d6755d7c74e74a76639d9c1da4 |
| Test S-nu's synthetic dry run 14: notes/test_s_nu_2026-10-13/dry/tsn_run_run14.json and its checkpoint (development and controls T3, T5, S2T; written by tsn_common a7e92ee1..., the frozen file with EXPECTED_SHA reset to 'TO_BE_FROZEN') | b7885ab5..., c0018934... |

### 0.5 Rules

1. **Freeze.** The prefix is the raw bytes of this file up to and including the marker line that ends the frozen text;
   the marker occurs once. Every script recomputes the sha256 and aborts unless it equals EXPECTED_SHA in
   SR/scripts/tst_common.py; with EXPECTED_SHA = 'TO_BE_FROZEN' every real run is refused before any file is written. At
   the freeze, after the final edit of this text, one dry tst_controls run confirms that the marker occurs once and
   prints the prefix sha256, which is then set as EXPECTED_SHA (and PROTOCOL set to this file's final path).
2. **Runtime and logs.** Codex CPython 3.12.14 with SR/scripts/_deps (numpy 2.5.3, scipy 1.18.1, mpmath 1.3.0; sympy
   1.14.0 for dip_common), BLAS threads 1, PYTHONIOENCODING=utf-8; ASCII logs; one log per script and run,
   SR/results/tst_<name>_runN_output.txt, never overwritten (failed runs are kept); records tst_<name>.json and
   tst_<name>_runN.json; the run's per-job checkpoint SR/results/tst_run_runN_checkpoint.jsonl (every exact point of every
   cone job; its sha256 is recorded). Every script prints its own sha256 and that of tst_common.py. No switch of another
   test (TSN_*, BAUL_*, TSS_*, BAU_E_*) may be set in the environment.
3. **Order.** tst_controls.py --run N, then tst_run.py --run N, which aborts unless tst_controls.json of the same run,
   prefix and mode records every control of sec. 4 passing. Stage R0 is the first stage of the run and runs alone.
4. **INCONCLUSIVE, INCOMPLETE, INVALID.** A failed control, a pin that differs at the start of the run, a failed R0 (a
   mismatch, or an R0 job that fails or does not restore its state), a stage-A worker that does not restore its state
   ("controls: stage A", referee N9), a carrier not reproduced at z_tail = 3 in stage A, a failed deduction check in
   stage A (a carrier whose tail set is unchanged but whose evaluation differs from its z_tail = 3 evaluation: by
   sec. 1.4 impossible unless the code or the runtime misbehaves), or a carrier whose sigma, recomputed after stage A,
   differs from its recorded sigma (1e-12 relative) or flag (referee N6) gives "Test S-nu-T: INCONCLUSIVE (controls:
   ...)" and nothing after it runs. The two start-up aborts (a pin that differs, the control gate of rule 3) print that
   line in their abort message and write no record, only the log, as in Test S-nu (referee N12). A cone job at the
   decisive threshold that fails or does not restore its state, or a fixed-point search at the decisive threshold with a
   worker that does not restore its state, gives "Test S-nu-T: INCOMPLETE (...)" and no label; a failed job, or a search
   worker that does not restore its state, at the recorded threshold is recorded (that threshold's label is not
   computed; referee S6). A search evaluation that raises or returns non-finite heavy masses ends that chart point's
   search with status 'error'; a detail evaluation at M* that disagrees with the converged step counts as an error. A
   stage-A evaluation that fails at a tail-threshold column counts as a search error at that threshold (at z_tail = 2
   and 1; at 2.9 and 3/1.4 it is recorded; at 3 it fails the reproduction); one that fails at a temperature column is
   recorded, and that carrier counts as not strict at that factor (referee S1). Both numbers are printed in the verdict
   line. Any error turns an EDGE-DEPENDENT head into INCONCLUSIVE (sec. 3.1). A crash of the script (a crash of the
   fixed-point search at the decisive threshold included; Test S-nu called that INCOMPLETE) is INVALID; its log is
   kept. A crash of the decisive stage at the recorded threshold is recorded ("NOT COMPUTED (crashed)"). Every verdict
   line and both abort messages carry the qualifier of sec. 3.3 (referee M1). After INCOMPLETE or INVALID caused by an
   external interruption (sleep, power, OS), the run may be repeated once, unchanged, as the next run number; the first
   run's logs, records and checkpoint are kept and cited below the marker. Any other repetition, or any code change, is a
   new test (referee S7).
5. **Fixed after the freeze:** the thresholds, temperatures, grid points, carriers, cells, inputs, tolerances, seeds,
   sizes, rules and the workload. A slower run is not cut.
6. **Development guards.** TST_DRY=1: the prefix is reported, not enforced; outputs only in NOTES/dry/; a real run writes
   only into SR/results. tst_run.py refuses TST_DRY without TST_SYNTH and TST_SYNTH without TST_DRY. The synthetic run
   uses Test BAU-L's synthetic texture at its tiny sizes (Test S-nu's synthetic path), compares stage R0 with Test S-nu's
   synthetic dry run 14 (grid point 3), takes as carriers every L1-consistent strict entry of that record (synthetic, any
   sigma), and evaluates sigma with Test S's synthetic pins; it adds a coverage pass of the decisive stage with a relaxed
   predicate (accepted, R_hi > 0). Synthetic runs only: TST_SYNTH_GRID and TST_SYNTH_Z restrict the grid points and
   thresholds; TST_SYNTH_EMPTY=1 removes every strict pass and carrier from the decisive stage (TST_SYNTH_EMPTY=B: the
   strict passes of stage B only, the carriers kept); TST_SYNTH_R0_FAIL=1 and TST_SYNTH_REPRO_FAIL=1 perturb the R0
   reference and one carrier's record in memory; TST_SYNTH_JOB_FAIL=j makes job j raise in its worker;
   TST_SYNTH_FP_ERROR=1 makes every evaluation of the first searched chart point raise; TST_SYNTH_A_ERROR=1 makes every
   stage-A evaluation at the decisive threshold raise (referee S1). So no T0 evaluation under a varied tail rule exists
   before the freeze.
7. **Reporting.** The verdict under the frozen rules first; every label with the numbers it rests on; deviations below the
   marker.
8. **Implementation choices** (where this text is silent) are listed in tst_common.py and printed at the top of every log.

## 1. Derivations and conventions (frozen)

### 1.1 The tail rule and where it acts

- Test BAU sec. 1.7: stage i is a tail stage iff z_start = M_i/T_c > 3 or M_i > m_R/3 (Test S-nu rebinds m_R/3 to M_WR/3,
  TAIL_M). Tail stages count in R_lo and R_hi (referee N3); a pass needs R_core,lo >= R_thr/2 over the non-tail stages
  (tail stages "supply at most half"). The rule exists because a state that is non-relativistic at the declared start of
  the history (z_start > 3) produces an asymmetry exponentially sensitive to the idealised starting temperature (H1: the
  thermal abundance at T_g = M_WR/13; H2: instantaneous reheating to T_RH), and because near M_WR the state is not a
  clean Yukawa state.
- In the frozen code the threshold is the module name bau_common.TAIL_Z = 3.0 (line 386). It is read at call time on
  exactly two lines (control T2): line 1564, the fast objective's core mask (J_pass = min(R, 2 R_core), which the polish
  maximises), and line 1623, the exact evaluator's tail set (R_core,lo and R_core,hi). R_lo, R_hi, HIERARCHICAL, TUNED,
  the Delta L = 2 flag, the heavy spectrum and every M_WR-dependent input do not depend on it.
- The CP asymmetry grows with the producer's mass, so Test BAU-L's polish drives the producer to the largest non-tail
  mass: z_start -> TAIL_Z from below (Test BAU caveat 1; Test BAU-E E1: "every strict pass has its producer's z_start
  within 0.02 of z_tail").

### 1.2 Which part of the rule binds

- At z_start = 3 the producer has M = 3 T_c = (3/13) M_WR = 0.23 M_WR in H1 and 3 T_RH = 0.066 M_WR in H2 (T_RH = 1e12 GeV
  x M_WR/m_R, Test S-nu D2); both lie below M_WR/3. So the mass part TAIL_M never binds a producer at a threshold
  z_tail <= 3 and is not varied [decision D3]; nor is the factor 1/2 of the pass rule (not a declared uncertainty
  of Test BAU).

### 1.3 The tail rebinding

- Inside a worker process, for the duration of one cone job or one exact evaluation, TAIL_Z is set to the job's
  threshold (install_tail) around Test S-nu's own functions: tsn_common.tsn_job (the M_WR rebinding around Test BAU-L's
  run_l_job) for a cone job, tsn_common.tsn_fp_job for a step of the fixed-point search, and the same sequence (TAIL_Z,
  then tsn_common.install_mwr, then baul_common.install of the card's chart) for an evaluation of stage A. Afterwards
  TAIL_Z is restored to its import-time object (restore_tail); every job reports whether all three restorations hold.
- With TAIL_Z = 3 the rebinding is a no-op: stage R0 and control T3 prove it on real cone jobs and on the carriers;
  control T5 proves that the search loop of this test equals Test S-nu's frozen loop at TAIL_Z = 3.
- Design A2 moves the starting temperatures through the inputs given to tsn_common.install_mwr: H1's band and T_c and
  H2's T_RH times x; with TAIL_Z = 3/x the classification M_i/(x T_c) > 3/x is the unscaled one (Test BAU-E E2; control
  T4).

### 1.4 What the published record settles (computed before the freeze from published numbers; NOTES/builder_scratch)

- A carrier whose tail set {i : M_i/T_c > z_tail or M_i > M_WR/3} at its own W_R mass is the same at z_tail as at 3 gets
  the same exact evaluation at both (sec. 1.1), so its strictness does not change; its spectrum, W_R mass, L1 consistency
  and sigma never depend on the tail rule.
- From the published spectra and W_R masses (T_c = M_WR/13 in H1, 1e12 GeV M_WR/m_R in H2):

| carriers | producer z_start at their W_R mass | tail set unchanged at z_tail 2.9 / 3/1.4 / 2 / 1 | sigma of those unchanged |
|---|---|---|---|
| 17 cell entries (k3-k7) | 2.99998-3.00000 | 0 / 0 / 0 / 0 | - |
| 25 fixed points (M* 1.03e13-2.36e13 GeV) | 2.063-2.975 (21 below 2.9) | 21 / 7 / 0 / 0 | 2.24-52.7 / 6.97-19.5 / - / - |

- Consequences, fixed before the run: at z_tail = 2.9 and 3/1.4 the OVERLAP survives with Test S-nu's own fixed points
  (design A's columns there only confirm it: the deduction check of sec. 2.2); at z_tail = 2 and 1 no carrier is
  protected, and the question is open. Observation 2 holds exactly for the cell entries; at their own link mass 21 of the
  25 fixed-point carriers are interior (z_start < 2.9).

### 1.5 The thresholds and temperatures [decision D1, D2, D7, D8]

- **Decisive threshold z_tail = 2** [D1], both histories: Test BAU-E's E1-2, the programme's own decisive value for this
  edge, and the mildest principled threshold the record does not settle (sec. 1.4). Its information content is low (the
  7 carriers that survive 3/1.4 have producers 3-5 % above it, and the re-search polishes straight to z_start -> 2 from
  below); z_tail = 1 carries more, and the qualifier of sec. 3.3 is graded by it (referee N11).
- **Recorded threshold z_tail = 1** [D2]: Test BAU-E's E1-1 (a factor 3 stricter), in stage B and stage A.
- **Stage A's columns** [D7]: z_tail = 3 (the reproduction), 2.9 (the edge of Test BAU caveat 1's interior count: caveat
  1 restricts the producer to z_start < 2.9, while TAIL_Z = 2.9 makes stages beyond 2.9 tail stages that may still
  supply up to half; the survival of sec. 1.4 holds under both, since those 21 carriers have no state in (2.9, 3];
  referee N1), 3/1.4 = 2.142857 (the builder's reading of the classification at the cold edge of H1's band, not a rule
  in Test BAU's text; referee N2), 2, 1.
- **Stage A2's temperatures** [D8]: x = 1/2, 1/1.4, 1.4, 2 (Test BAU-E E2's factors), classification held; recorded.

### 1.6 What does not change

- Test S-nu's grid points 2-7 and their typed inputs, the cells of all eight grid points, the cap, H2's scaled T_RH, the
  sigma pins and chain, the fixed-point tolerance (2e-3), range ([1e10 GeV, 1.25 m_R]), steps and 32-evaluation limit, the
  grid-short floor (1e8 GeV), Test BAU-L's sizes ((16, 32, 8, 32, 4) for L-II and L-II+, (15, 16, 4, 16, 2) for L-II-U and
  L-II-Y) and scan seeds (S_A = 20260930400000, S_B = 20260930900000) [decision D5]: the Sobol designs, the
  fail-objective polishes and the calibration draws are Test S-nu's, while the pass-objective polishes follow the new
  threshold (they start from the top J_pass points under the new core mask and end elsewhere), so stage B is paired
  with Test S-nu only in part and no paired statistic is computed (referee N4); stage R0 is an exact reproduction.
- Not re-run [decision D14]: grid points 0-1 (sec. 2.3: a fixed point started there reaches M_A = 2.407e13 GeV only at
  M*/M_k <= 0.67 (grid point 1) or <= 0.53 (grid point 0), against a run-1 minimum of 0.72; grid point 2, omitted in
  draft v2, is re-searched, referee M2) and Test S-nu's recorded variant H2-FIXED (a question about D2, not about the
  tail rule).

## 2. What is computed

### 2.1 Stage R0 (first, alone) [decision D6]

- Grid point 3 (M_WR = 2.3132106483180504e13 GeV): Test S-nu's eight cone jobs (four cards, two histories) at
  TAIL_Z = 3 through this test's wrapper, compared with Test S-nu run 1's checkpoint: per job the exact points in order
  (every recorded number to 1e-12 relative, expected 0; flags, classes, seeds, tags and lists exactly; the doublet
  records), the scan statistics, the strict count and the summary labels (tsn_common.r0_compare, unchanged).

### 2.2 Stage A (design A) [decision D7, D8, D12]

- **The carriers:** Test S-nu run 1's cell-consistent entries with sigma >= sigma_hi (17; sigma at M_k) and its converged
  strict fixed points with sigma >= sigma_hi (25; sigma at M*): 42 carriers, 35 chart points (card, history, class, u, sign
  of vt), read from SR/results/tsn_run_run1.json.
- **Each carrier at the W_R mass where Test S-nu counted it:** a cell entry at its grid point with Test S-nu's typed grid
  inputs, a fixed point at M* with the inputs derived there by DIP's running (tsn_common.derive_inputs); Test BAU's frozen
  exact evaluator (mpmath reconstruction, full bracket) under Test S-nu's M_WR rebinding and Test BAU-L's install of the
  card's chart and cap.
- **Columns:** TAIL_Z = 3, 2.9, 3/1.4, 2, 1 (x = 1); and x = 1/2, 1/1.4, 1.4, 2 with TAIL_Z = 3/x. 378 evaluations.
- **Reproduction** [D12]: the TAIL_Z = 3 column must reproduce the record: a cell entry its recorded entry and the full
  exact point of the checkpoint (R0's fields), a fixed point its converged step (spectrum, R_lo, R_core_lo, Delta, y_t^PS,
  strict, accepted, exists), every number to 1e-12 relative (expected 0), every flag equal. Otherwise INCONCLUSIVE.
- **Recorded per threshold:** the carriers that stay strict (with their sigma), the carriers whose tail set is
  unchanged, the deduction check of sec. 1.4 (each of those reproduces the TAIL_Z = 3 evaluation exactly; a failure
  ends the run INCONCLUSIVE, rule 4) and the evaluation errors (at z_tail = 2 and 1 they count as search errors of that
  threshold, rule 4; referee S1).
- **Recorded per temperature:** the carriers that stay strict and whether the classification held (the tail set equal to
  the TAIL_Z = 3 one); a carrier whose classification moves, or whose evaluation fails, at a factor counts as not strict
  there, and both are counted in the verdict line (referee N5; by the referee's arithmetic on the published spectra no
  classification moves, the nearest state lying 1.9e-8 below z = 3). The TEMPERATURE labels, per history as Test BAU-E
  states them (the primary labels; H1 carries 38 carriers, H2 4): TEMPERATURE-ROBUST iff some carrier of the history
  with sigma >= sigma_hi is a strict pass, with its classification held, at every factor in {1/1.4, 1, 1.4} (Test
  BAU-E's rule), else TEMPERATURE-FRAGILE (NO CARRIER for a history without one); the counts at those three factors and
  at all five; and overall, some carrier in either history (an OR that Test BAU-E did not use; referee N5).

### 2.3 Stage B (design B) [decision D4]

- Grid points 2-7 [D4; grid point 2 added after the referee, M2], eight cone jobs each (Test S-nu's tasks: four cards,
  two histories, Test BAU-L's sizes and seeds, cap f_max w_k), with TAIL_Z = 2, and the same 48 jobs with TAIL_Z = 1
  (recorded) [D2]; one pool of eight worker processes, longest first. Every job returns whether its worker restored the
  tail rebinding, the M_WR rebinding and Test BAU-L's overrides.
- Why grid points 2-7 (Test S-nu run 1's record, read by the referee, M2): every cell carrier lies at grid points 3-7 and
  every strict fixed point with sigma >= sigma_hi started there (k3 3, k4 3, k5 6, k6 7, k7 6). The cells of grid points
  0-1 cannot reach sigma_hi (fact (v)); grid point 2's strict band (0.81, 2.82] can (when M_eff^2/sum M^2 <~ 0.62; run
  1's strict fixed points span 0.54-1.00 in that ratio), though its best run-1 cell entry had sigma 1.26. A strict fixed
  point whose producer sits at the tail edge at its grid point and does not move with M_WR converges at M* >= M_k; but
  run 1 has 3 of 77 strict fixed points below their start grid point (M*/M_k = 0.72-0.84, from k0-k1: an interior
  producer, and two H2 producers whose mass falls with M_WR), and the re-search replaces run 1's chart points, so run
  1's statistic for grid points 0-2 (every strict fixed point started there converged at M* >= 2.91e13 GeV) does not
  transfer. From grid point 2 a ratio below 0.8325 lands below M_A = 2.407e13 GeV, where every strict fixed point
  reaches sigma_hi (sigma_hi is possible up to M_C = 2.969e13 GeV; run 1's 13 strict fixed points between M_A and M_C
  have sigma 0.96-1.94): grid point 2 is re-searched. Grid points 0-1 need M*/M_k <= 0.67 and <= 0.53 to reach M_A,
  below run 1's minimum of 0.72: they are not re-searched [D14]. Passes found at grid points 0-1 under the stricter rule
  are therefore not searched, so an EDGE-DEPENDENT head is scoped to grid points 2-7 (a small bias towards
  EDGE-DEPENDENT, accepted for the budget).
- **The producer z_start profile** (recorded and printed per threshold; referee S5, option (b)): for every strict pass
  of the threshold's cone jobs (every exact point that passes strictly, before deduplication), the z_start = M/T_c of
  its dominant state at its grid point; the number, min, median and max, the count within 0.02 below z_tail and the
  count above z_tail. The polish should drive producers to z_start -> z_tail from below (sec. 1.1); the profile is the
  run's own evidence that the workers' fast objective (bau_common line 1564) follows the rebinding, which R0 (z = 3)
  cannot show. No head depends on it.

### 2.4 The decisive stage at each threshold [decision D9, D11]

- **Entries, cells, sigma:** tsn_run.decisive_stage unchanged on the strict passes of the threshold's jobs (Test BAU's
  strict predicate on the recorded fields; R_core_lo is the threshold's): deduplication, the link classification against
  all eight cells, sigma at M_k, Test S-nu's per-grid-point summary.
- **The fixed-point search** [D11]: Test S-nu's (its sec. 2.6: start rule, steps, statuses, tolerance, range, 32
  evaluations, grid-short rule) with every evaluation under the threshold (tsn_common.tsn_fp_job inside the tail
  rebinding). Each converged strict fixed point is evaluated once more at M* (stage A's evaluation) to record its
  dominant state; that evaluation must agree with the converged step (spectrum, R_lo, strictness), else it counts as a
  search error.
- **The carriers** that stay strict at the threshold (stage A), with their sigma (recomputed with Test S-nu's sigma_row
  at the recorded spectrum and W_R mass; after stage A it is asserted equal to the recorded sigma, 1e-12 relative, and
  flag, rule 4; referee N6) and their link-cap row (the cell's (0, 0, sqrt(8 x 1.25) M_k) or (0, 0, sqrt(8) M*)). A
  carrier whose stage-A evaluation at the threshold failed counts as a search error there (rule 4; referee S1).
- **The decisive set** [D9]: the cell-consistent entries, the converged strict fixed points and the carriers that stay
  strict, together. Test S's label rule (its sec. 3.1, thresholds inclusive; FULL with the smallest link-cap row; S1
  read from Test S's controls run 1) on the decisive set gives the threshold's label; the same per X-parity. Because the
  carriers were selected by sigma >= sigma_hi and grid points 0-1 are not re-searched, FULL is not tested: a union that
  meets the FULL condition is reported as OVERLAP with the FULL condition recorded (printed "OVERLAP (FULL condition
  met)"), per X-parity and for the cells alone and the fixed points alone too (referee S2); the head is unaffected
  (sec. 3.1). n counts rows: a carrier that the re-search finds again, or a chart point that is both a cell entry and a
  fixed point, enters the union twice; no label changes (referee N7).

### 2.5 Recorded extras (no head depends on them)

- Per threshold: the cells alone, the fixed points alone (with Test S-nu's FIXED-POINT flags), the X-parity labels, the
  interior count (strict passes whose dominant state has z_start < z_tail - 0.1 at the W_R mass of their leptogenesis,
  Test BAU-E's count; overall and among those with sigma >= sigma_hi), the producer z_start profile (sec. 2.3), the
  per-grid-point summaries, the grid-short counts and the search statuses.
- **CELL-ONLY** (printed): the union is OVERLAP or FULL while no converged strict fixed point and no carrier reaches
  sigma_hi (among the rows Test S's rule counts): the head rests on the cells' tolerance (Test S-nu Observation 1;
  referee S4). Test S-nu's FIXED-POINT-FRAGILE (the cells' label is OVERLAP or FULL and the fixed points' label is not)
  and FIXED-POINT-CANDIDATES (the reverse) are printed when set.
- Stage A's tables, its evaluation errors per column and the TEMPERATURE labels (sec. 2.2).
- Synthetic runs only: the coverage pass.

## 3. Labels and verdict line

### 3.1 The head [decision D10]

- **EDGE-ROBUST:** the label at z_tail = 2 is OVERLAP or FULL (a FULL is printed "OVERLAP (FULL condition met)",
  sec. 2.4).
- **EDGE-DEPENDENT:** the label at z_tail = 2 is MARGINAL, FAIL or EMPTY, no strict pass is unresolved (Test S-nu's
  grid-short rule) and no search evaluation failed (a carrier's stage-A evaluation at z_tail = 2 included; rule 4,
  referee S1).
- **INCONCLUSIVE (grid short | search errors | grid short; search errors):** the label is MARGINAL, FAIL or EMPTY and
  some strict pass is unresolved or some search evaluation (or stage-A evaluation at z_tail = 2) failed (the computed
  label recorded: "labels computed (not a verdict)"). INCONCLUSIVE (S1) if Test S's S1 conditions failed (not
  expected).

### 3.2 Recorded labels

- The label at z_tail = 1 (its head as if it were decisive), the X-parity labels, cells alone, fixed points alone, the
  flags (sec. 2.5), the interior counts, the producer z_start profiles, stage A's counts and evaluation errors per
  threshold and temperature, the TEMPERATURE labels (per history and overall).

### 3.3 P_U and the reading [decision D13]

- No frozen label is changed. Test S-nu's P_U SUPERSELECTED stands; this test attaches a qualifier to its citation:
  "edge-robust at z_tail = 2" (EDGE-ROBUST); "robust down to z_tail = 3/1.4 (record, sec. 1.4); edge-dependent at
  z_tail = 2 within a re-search of grid points 2-7" (EDGE-DEPENDENT); "robust down to z_tail = 3/1.4 (record, sec. 1.4);
  z_tail = 2 undecided (Test S-nu-T <head>)" (INCONCLUSIVE, INCOMPLETE, INVALID).
- The EDGE-ROBUST qualifier is graded by the recorded threshold (referee N11): "edge-robust at z_tail = 2 and 1" when
  the label at z_tail = 1 is OVERLAP or FULL; otherwise "edge-robust at z_tail = 2 (z_tail = 1: <label>)", with <label>
  the label at z_tail = 1, or NOT COMPUTED. <head> is the head word (INCONCLUSIVE, INCOMPLETE or INVALID) without its
  parenthesis. The qualifier is printed in the verdict line after "reading:" for every head, and in the two start-up
  abort messages of rule 4 (referee M1).

### 3.4 Verdict line

"Test S-nu-T: <head> (z_tail 2: Test S's rule on the L1-consistent strict passes of the re-search at k2-k7 and the
carriers that stay strict: <label> [n entries at {k: n, 'fixed points': n, 'carriers': n}, sigma min/median/max, link-cap
sigma, capped n, excluded n]) ; X-parity P: <label> (n) ; X-parity P o Z2^L: <label> (n) ; cells alone <label> (n) ; fixed
points: <label> (n converged strict fixed points, sigma max ; n converged of m searched, ..., statuses) ; interior
(producer z_start < 1.9 at its W_R mass): n of N (sigma >= sigma_hi: n of N) ; producer z_start of the strict passes of
stage B: n strict passes, max z, n within 0.02 below z_tail, n above z_tail ; grid: <Test S-nu's per-grid-point text> ;
z_tail 1 (recorded): <label> (n, sigma max ; cells n, fixed points n, carriers n ; producer z_start: <profile> ; grid
short: yes|no ; search errors n (stage-A n) [; flags]) ; carriers (Test S-nu run 1: 42, 42 with sigma >= sigma_hi)
strict at z_tail 3 / 2.9 / 2.14286 / 2 / 1: n / n / n / n / n (tail set unchanged: n / ... ; deduction check PASS|FAIL) ;
stage-A errors at z_tail 2: n ; at the other threshold columns: n ; temperatures (classification held): H1 <label> (n
of 38), H2 <label> (n of 4) ; overall (some carrier in either history) <label> (strict at x/1.4..x1.4: n of 42 ; at
x/2..x2: n of 42 ; classification moved n ; evaluation errors n) ; R0 PASS (n exact points, max deviation d) ;
reproduction PASS (42 carriers, max deviation d ; sigma recomputed, max deviation d) ; grid short: yes|no (...) ;
search errors: n (stage-A n) ; reading: <sec. 6> ; qualifier: <sec. 3.3>" [; labels computed (not a verdict): <label>]
[; CELL-ONLY] [; FIXED-POINT-FRAGILE] [; FIXED-POINT-CANDIDATES] [; DETAIL-DISAGREES (n)]. A label that meets the
FULL condition is printed "OVERLAP (FULL condition met)" (sec. 2.4). "Test S-nu-T: INCONCLUSIVE (controls: ...) ;
qualifier: ...", "Test S-nu-T: INCOMPLETE (...) ; qualifier: ..." and "Test S-nu-T: INVALID (crash: ...) ; qualifier:
..." as rule 4.

## 4. Controls (tst_controls.py, all must pass before tst_run.py; R0 is the run's first stage)

- **C0 pins:** every file of sec. 0.4; the prefixes of Test BAU, Test BAU-L, Test S and Test S-nu recomputed (one marker
  each); this protocol's prefix (enforced in a real run; one marker in a dry run); runtime versions; Test BAU's K0;
  provenance: Test S-nu run 1 (run 1, not dry or synthetic, its prefix, written by the frozen tsn_common and tsn_run, head
  OVERLAP, its checkpoint's sha256), its controls run 1 (all pass), its synthetic dry run 14 (dry and synthetic, the
  writers of sec. 0.4, every grid point); Test S's S1 and P_U card; no switch of another test in the environment.
- **T1 the tail rebinding:** (a) install and restore by identity; (b) composition with Test S-nu's M_WR rebinding at
  grid point 3 and Test BAU-L's install for the charts L, U and Y at every threshold (every name carries its value inside,
  everything restored after); (c) inside spawned workers, at every threshold and in both histories, the frozen exact
  evaluator's tail set equals {i : M_i/T_c > z or M_i > M_WR/3} on 30 synthetic type-I spectra at grid point 3's inputs
  (at least 5 with a state at 1 < z_start <= 3; at z_tail 2 and 1 at least one whose tail set differs from the frozen
  one, so the check discriminates) and the worker saw TAIL_Z = z; (d) a forced failure inside the job wrapper (no scan)
  restores everything.
- **T2 the static audit:** the lines of bau_common, bau_run, baul_common, tss_common, tsn_common, tsn_run, dip_common and
  pt_engine that mention TAIL_Z are exactly bau_common 386, 1564, 1623; the only by-value import of a test module is
  bau_run line 13 (np, say, hdr); Test S-nu's own audit of its M_WR-rebound names (33 pairs) holds.
- **T3 the reproduction at the frozen rule:** the 42 carriers at TAIL_Z = 3, x = 1 through stage A's evaluation (every
  recorded number to 1e-12, expected 0; cell entries also against the checkpoint's full exact point), and the 25 fixed
  points also through the search's evaluation (tst_fp_job) and Test S-nu's frozen tsn_fp_job (field for field equal);
  every carrier's sigma recomputed with Test S-nu's sigma_row (Test S's pins, primary chain) equals the recorded sigma
  and flag (1e-12; the check of rule 4, referee N6); the same for the synthetic carriers of Test S-nu's dry run 14 (with
  Test S's synthetic pins). Only already published numbers are reproduced.
- **T4 the temperatures of A2:** inside spawned workers, at every factor and in both histories, the histories carry x
  times the temperatures (1e-12), the exact tail set is the unscaled classification and the staged set follows the
  scaled temperature (30 synthetic spectra each).
- **T5 the search loop:** on Test S-nu's synthetic dry run 14: the decisive stage rebuilt from its checkpoint with
  tsn_run.decisive_stage equals the record's entries; this test's search loop at TAIL_Z = 3 gives exactly the rows,
  statuses, steps, labels, unresolved passes and errors of Test S-nu's frozen loop and of the record; the detail
  evaluations agree with the converged steps.
- **S2T the logic on hand-built cases:** the head (9 cases); Test S's rule on unions of cells, fixed points and carriers
  (8 cases, the FULL condition reported as OVERLAP, and the X-parity split, twice); stage A's summary (reproduction,
  counts, the deduction check, the TEMPERATURE labels, the classification check, each with a broken copy refused; the
  evaluation errors per column and a moved classification); the interior count; the verdict line (10 cases: EDGE-ROBUST
  with a recorded threshold, and with the FULL condition, z_tail = 1 OVERLAP, CELL-ONLY, FIXED-POINT-FRAGILE and
  stage-A errors; EDGE-DEPENDENT with the recorded threshold not computed; grid short; the R0, stage-A, reproduction,
  deduction and sigma exits; INCOMPLETE), each with its qualifier; the qualifier (9 cases); CELL-ONLY (7 cases); the
  producer z_start profile; the R0 comparison on Test S-nu's synthetic checkpoint (itself passes; four broken copies
  refused); the carrier comparison (two broken copies refused); the carriers' sigma check (a broken copy refused).
- **The fast objective under the rebinding (referee S5).** No control checks bau_common line 1564 at z != 3 (T1 (c)
  checks line 1623; R0 runs at z = 3). The pre-freeze evidence is synthetic dry run 3 (NOTES/dry/tst_run_run3_output.txt
  and its checkpoint; Test BAU-L's synthetic texture at grid points 3-7): at z_tail 2 its 18 strict passes of stage B
  have their producer at z_start up to 1.99999989, 4 of them within 0.02 below z_tail and none above; of its exact
  points with R_lo >= R_thr, 81 at z_tail 2 and 47 at z_tail 1 have their producer within 0.02 below z_tail (the polish
  moved to the new edge, as in Test BAU-E E1; at z_tail 1 its 15 strict passes have their producer at z_start <= 0.49).
  The run records the profile of sec. 2.3 at both thresholds.
- **R0** (tst_run.py, first stage): sec. 2.1.

## 5. Priors

Written by the orchestrator on the author's instruction, after reading sec. 1.4 and the disclosures (sec. 0.2), before
the freeze.

| outcome | prior |
|---|---|
| R0 PASS and reproduction PASS | 96 % |
| head EDGE-ROBUST / EDGE-DEPENDENT / INCONCLUSIVE / INCOMPLETE or INVALID | 68 % / 16 % / 7 % / 9 % |
| z_tail = 1 (recorded) OVERLAP or FULL | 45 % |
| some carrier strict at z_tail = 2 | 15 % |
| TEMPERATURE-ROBUST (overall: some carrier in either history, sec. 2.2) | 70 % |
| X-parity P o Z2^L label OVERLAP at z_tail = 2 | 15 % |

(Reasoning, not computed: at z_tail = 2 the polish moves the producer to two thirds of its z = 3 mass, and the CP
asymmetry falls roughly in proportion; the cell carriers' R_lo of 1.06-14.9 (5.1-14.9 for the L-II-U H1 cells at k3-k6,
2.0-4.7 at k7, 14.0 and 1.06 for the two H2 cells, 1.21 for the L-II+ cell; the two below 1.47 would not survive a 2/3
scaling) and the interior fixed points' 4.3-5.6 leave room. The carriers themselves mostly lose their producer to the
tail.)

The probabilities were written before the referee's report and before the scope change of M2 (grid point 2 added to
the re-search, which can only add strict passes); they are kept. The R_lo figures of the reasoning were corrected after
the referee (S3).

## 6. What the outcomes mean

- **Scope of every label.** The entries are the strict passes that Test BAU-L's search, run unchanged except for the tail
  threshold at Test S-nu's grid points 2-7, finds, the continuations of their chart points to a W_R mass where the link
  holds, and Test S-nu's carriers at their own W_R mass; grid points 0-1 are not re-searched (sec. 2.3). The search
  maximises the asymmetry, not the link. The scope is Test BAU-L's (minimal doublet content, c_M = 0, real vt, the two
  histories) and Test S-nu's (T0 at the W_R mass, D2).
- **EDGE-ROBUST.** Some spectrum makes the baryon asymmetry with no stage beyond z_start = 2 carrying the pass, with its
  leptogenesis at its own link W_R mass, and has sigma >= sigma_hi: Test S-nu's OVERLAP does not rest on producers between
  z_start = 2 and 3 (Test BAU-E's standard, the one under which Test BAU's own pass was certified). Observation 2's
  caveat is retired; P_U SUPERSELECTED stands with Test S-nu's other caveats (kinematics, not dynamics; the input count
  does not fall; brane-localised X terms; the moduli of K and tunnelling; T0 at the W_R mass; Test BAU-L's scope). With
  the recorded z_tail = 1 also OVERLAP, the OVERLAP survives a rule stricter by a factor 3 (the qualifier then reads
  "edge-robust at z_tail = 2 and 1", sec. 3.3). With CELL-ONLY printed (sec. 2.5) it rests on the cells' tolerance
  alone, as Test S-nu's Observation 1 describes.
- **EDGE-DEPENDENT.** Under z_tail = 2 no L1-consistent strict pass that the re-search finds at grid points 2-7 (cells
  and fixed points), and no carrier, reaches sigma_hi. The record keeps the OVERLAP down to z_tail = 3/1.4 (sec. 1.4), so
  the OVERLAP rests on producers at 2 < z_start <= 2.14 at their link mass. Test S-nu's verdict stands under its frozen
  rules; it is cited with the qualifier of sec. 3.3. The negative is search-limited (Test BAU-L's search with Test
  S-nu's seeds, grid points 2-7).
- **INCONCLUSIVE.** As in Test S-nu: an unresolved pass may be L1-consistent below the search's reach, or a search
  evaluation (or a carrier's stage-A evaluation at the threshold) failed; an EDGE-DEPENDENT label does not cover them.
  INCONCLUSIVE, INCOMPLETE and INVALID are cited with the "undecided" qualifier of sec. 3.3.
- **Stage A.** A carrier strict at z_tail = 2 or 1 is a pass of that rule at its own W_R mass (it enters the decisive
  set). A carrier lost there says only that this spectrum rests on its producer. The TEMPERATURE labels say, per history
  and overall, whether the carriers depend on their declared starting temperature to within x/1.4.

## 7. Scripts, outputs, budget

- SR/scripts/tst_common.py: pins, guards, start-up, records; the tail rebinding; the worker functions (cone job, exact
  evaluation, fixed-point evaluation); the carriers, their reproduction and their sigma check; R0's reference; the
  fixed-point loop; the union (the FULL condition reported as OVERLAP), the head, the flags, the interior count, the
  producer z_start profile, the qualifier, the verdict line.
- SR/scripts/tst_controls.py: C0, T1-T5, S2T -> SR/results/tst_controls_runN_output.txt, tst_controls.json,
  tst_controls_runN.json.
- SR/scripts/tst_run.py: the kappa tables; stage R0; stage A; stage B; the decisive stage at each threshold; the verdict
  line -> SR/results/tst_run_runN_output.txt, tst_run.json, tst_run_runN.json, tst_run_runN_checkpoint.jsonl.
- Budget (estimates, not rules; Test S-nu run 1's job seconds at grid points 2-7, eight busy workers): stage B 68,778
  CPU-s per threshold (57,306 at grid points 3-7 and 11,472 at grid point 2, referee M2; about 2.4-2.7 h wall on eight
  workers; the six L-II H1 jobs of 2,670-2,900 s set the packing), so about 4.8-5.4 h for the two thresholds; stage R0
  about 48 min (its longest job 2,896 s); stage A about 1,000 CPU-s (2-3 min); the kappa tables about 6 min; the
  decisive stages and searches a few minutes each (Test S-nu run 1: 238 chart points, 1024 evaluations, 323 s). In all
  about 6.3-6.9 h wall (about 43 h CPU); about 3.6-4.1 h (about 24 h CPU) without the recorded threshold in stage B. Job
  times under a stricter rule are not measured before the freeze. Controls about 3-4 min (dry runs: 2.7-3.6 min).

(Results follow below; nothing above this line was edited after the run.)

## Freeze record (14 October 2026, about 20:15)

- **Frozen** from NOTES/protocol_draft_v3.txt by NOTES/freeze_tst.py (the status sentence set). Prefix sha256
  8a554651056bce5c91e42fbf37f0c98e9a658726eb3c6d0268dd9370f4c1c023 (one marker), printed by freeze_tst.py and confirmed by dry tst_controls run 10 (prefix source: this file), then
  set as tst_common.EXPECTED_SHA.
- **Scripts at the freeze (sha256):** tst_common.py 399c4791276e57e3c5ae6ced4275c920df8024181a1375ce5215ba447a7e1db1 (EXPECTED_SHA set; with that line reset to 'TO_BE_FROZEN' it is
  d747d48a0cc8d9e0da63f65f85cf4fbd3fbe4cfb99628ff886ea60b31806c5f6, the file of the dry runs below), tst_controls.py bc4864cff71d558e760c5f476884a396b9a4827cf510f2e5f29a57f367348147,
  tst_run.py 521f5302009b74154a47f407b0276582b752aafd366ff7a45ad714ea6ad5e180. Pinned imports unchanged (C0 MATCH in every run below).
- **Referee:** NOTES/referee_report.txt (FREEZE AFTER FIXES: 2 Major, 7 Minor, 12 Notes); dispositions
  NOTES/referee_disposition.txt (every Major and Minor finding adopted, the Notes as wording; M2 by its preferred fix,
  grid point 2 added to the re-search). The builder's three wording calls after the referee (the S3 R_lo text, the
  TEMPERATURE-ROBUST row read as the overall label, "at the other threshold columns") were accepted by the orchestrator.
- **Dry runs of the final code** (NOTES/dry/):
  - tst_controls runs 8, 9 and 10: ALL PASS (C0; T1-T5; S2T). T3 reproduces the 42 real carriers at the frozen rule,
    their sigma included, with deviation 0.
  - tst_run run 8 (synthetic; grid point 3, z_tail 2, every strict pass removed, a forced stage-A error): R0 PASS (298
    points, deviation 0); "INCONCLUSIVE (search errors)" with the stage-A errors printed and the qualifier "z_tail = 2
    undecided" (before the S1 fix this case read EDGE-DEPENDENT).
  - tst_run run 9 (synthetic; grid points 2-7, z_tail 2 and 1, 8 + 96 jobs, 54 min): R0, stage A and the sigma check
    pass; no job failed; z_tail 2 union OVERLAP (strict passes' producer z_start up to 1.999999888, none above 2);
    z_tail 1 OVERLAP; synthetic head EDGE-ROBUST with the graded qualifier.
  - Not run end to end: the N9, N6 and S6 exits, a printed FULL condition, CELL-ONLY, grid short, a deduction failure,
    a crash (S2T and code reading cover them).
- **Next:** tst_controls.py --run 1, then tst_run.py --run 1 (real), Codex CPython 3.12.14, eight workers.

## Results (run 1, 14-15 October 2026)

**Verdict (frozen rules):**

Test S-nu-T: EDGE-ROBUST (z_tail 2: Test S's rule on the L1-consistent strict passes of the re-search at k2-k7 and the carriers that stay strict: OVERLAP [34 entries at {2: 3, 3: 2, 4: 4, 5: 4, 6: 2, 'fixed points': 19}, sigma min 0.2402 median 3.718 max 35.11, link-cap sigma 0.1498, capped 2, excluded 0]) ; X-parity P: OVERLAP (n 24) ; X-parity P o Z2^L: MARGINAL (n 10) ; cells alone OVERLAP (n 15) ; fixed points: OVERLAP (19 converged strict fixed points, sigma max 24.55 ; 66 converged of 76 searched, 0 repeated chart points merged, 0 passes with no start in range ; statuses {'converged': 66, 'left the range': 9, 'not converged': 1}) ; interior (producer z_start < 1.9 at its W_R mass): 16 of 34 (sigma >= sigma_hi: 6 of 20) ; producer z_start of the strict passes of stage B: 76 strict passes, max 2.0000000, 70 within 0.02 below z_tail, 0 above z_tail ; grid: k2 M_WR 2.8915e+13: strict 21 [L-II 1, L-II-U 12, L-II-Y 1, L-II+ 7] unique 21, consistent 3, branch 10, lighter 10, best sigma 1.141 ; k3 M_WR 2.3132e+13: strict 18 [L-II 2, L-II-U 10, L-II-Y 2, L-II+ 4] unique 18, consistent 2, branch 6, lighter 12, best sigma 2.387 ; k4 M_WR 1.8506e+13: strict 11 [L-II 0, L-II-U 9, L-II-Y 0, L-II+ 2] unique 11, consistent 4, branch 2, lighter 5, best sigma 6.985 ; k5 M_WR 1.4805e+13: strict 13 [L-II 0, L-II-U 13, L-II-Y 0, L-II+ 0] unique 13, consistent 4, branch 5, lighter 6, best sigma 14.59 ; k6 M_WR 1.1844e+13: strict 13 [L-II 0, L-II-U 13, L-II-Y 0, L-II+ 0] unique 13, consistent 2, branch 6, lighter 6 (below grid 5), best sigma 35.11 ; k7 M_WR 9.4749e+12: strict 0 [L-II 0, L-II-U 0, L-II-Y 0, L-II+ 0] unique 0, consistent 0, branch 0, lighter 0, best sigma - ; z_tail 1 (recorded): OVERLAP (n 10, sigma max 15.07 ; cells 0, fixed points 10, carriers 0 ; producer z_start: 38 strict passes, max 1.0000000, 33 within 0.02 below z_tail, 0 above z_tail ; grid short: no ; search errors 0 (stage-A 0) ; FIXED-POINT-CANDIDATES) ; carriers (Test S-nu run 1: 42, 42 with sigma >= sigma_hi) strict at z_tail 3 / 2.9 / 2.14286 / 2 / 1: 42 / 21 / 7 / 0 / 0 (tail set unchanged: 42 / 21 / 7 / 0 / 0 ; deduction check PASS) ; stage-A errors at z_tail 2: 0 ; at the other threshold columns: 0 ; temperatures (classification held): H1 TEMPERATURE-ROBUST (37 of 38), H2 TEMPERATURE-ROBUST (3 of 4) ; overall (some carrier in either history) TEMPERATURE-ROBUST (strict at x/1.4..x1.4: 40 of 42 ; at x/2..x2: 39 of 42 ; classification moved 0 ; evaluation errors 0) ; R0 PASS (1298 exact points, max deviation 0.0e+00) ; reproduction PASS (42 carriers, max deviation 0.0e+00 ; sigma recomputed, max deviation 0.0e+00) ; grid short: no (5 strict passes below 8.4746e+12 GeV ; unresolved: 0 below the grid, 0 bottom exits with the line root above 1e+08 GeV) ; search errors: 0 (stage-A 0) ; reading: the OVERLAP survives the stricter tail rule: some L1-consistent strict pass has sigma >= sigma_hi while its stages with z_start > z_tail at the W_R mass of its leptogenesis supply at most half of R_thr (Test BAU-E's standard); Test S-nu's P_U SUPERSELECTED does not rest on stages between z_tail and 3 carrying the pass (kinematics, not dynamics; Test S-nu sec. 6 caveats) ; qualifier: edge-robust at z_tail = 2 and 1

### Run

- tst_controls run 1 (real): ALL PASS, prefix check PASS. tst_run run 1 (real): started 20:20:41, ended 01:57; stage R0
  1609 s, stage A 130 s, stage B 17,950 s (104 cone jobs: 8 in R0, 96 in the re-search; none failed, every worker
  restored), the decisive stages 224 s. Record SR/results/tst_run_run1.json; log tst_run_run1_output.txt; checkpoint
  tst_run_run1_checkpoint.jsonl (sha256 04410410d7bd7401e91d6df989e6be97317818d49ed82f64b4880cdff40a8585).
- **R0 PASS:** grid point 3's eight cone jobs at z_tail = 3 through this test's wrapper reproduce Test S-nu run 1
  exactly (1298 exact points, every recorded number at relative deviation 0).
- **Reproduction PASS:** the 42 carriers at z_tail = 3 reproduce Test S-nu's record exactly (deviation 0; sigma
  recomputed, deviation 0).

### Stage A (the carriers)

- Strict at z_tail 3 / 2.9 / 3/1.4 / 2 / 1: 42 / 21 / 7 / 0 / 0, exactly the carriers whose tail set is unchanged
  (deduction check PASS; sec. 1.4 confirmed). No evaluation error.
- Temperatures (classification held, Test BAU-E's E2): TEMPERATURE-ROBUST in H1 (37 of 38 carriers strict at every
  factor from x/1.4 to x1.4) and in H2 (3 of 4); overall 40 of 42 from x/1.4 to x1.4 and 39 of 42 from x/2 to x2; no
  classification moved; no error.

### Stage B and the decisive stage at z_tail = 2

- Strict passes per grid point: k2 21, k3 18, k4 11, k5 13, k6 13, k7 0 (Test S-nu at z_tail = 3: 41, 37, 20, 14, 11,
  15). The polish followed the new threshold: of the 76 strict passes, the producer's z_start reaches at most 2.0000000,
  70 lie within 0.02 below z_tail and none above (sec. 2.3, referee S5).
- L1-consistent set: 34 entries (15 cells: k2 3, k3 2, k4 4, k5 4, k6 2; 19 converged strict fixed points; no carrier
  stays strict): OVERLAP. At or above sigma_hi: 12 cells (k3-k6, sigma 2.39-35.1, all L-II-U|H1) and 8 fixed points
  (M* = 1.26e13-2.32e13 GeV, sigma 2.38-24.6; L-II-U, 7 in H1 and 1 in H2), all under X-parity P.
- Interior producers (z_start < 1.9 at the W_R mass of the leptogenesis): 16 of the 34; 6 of the 20 at or above sigma_hi.
- Labels: OVERLAP; cells alone OVERLAP (n 15); fixed points alone OVERLAP (19, sigma max 24.55); X-parity P OVERLAP
  (n 24); X-parity P o Z2^L MARGINAL (n 10: fixed points only, at M* >= 2.87e13 GeV, sigma <= 1.35); no flag (not
  CELL-ONLY, no FIXED-POINT flag). Search: 76 chart points, 66 converged, 9 left the range, 1 not converged; grid short:
  no (5 strict passes below the grid, all resolved); search errors 0.

### z_tail = 1 (recorded)

- Strict passes: k2 22, k3 13, k4 1, k5 2, k6 0, k7 0 (producer z_start at most 1.0000000; 33 of 38 within 0.02 below,
  none above); no cell-consistent entry.
- Ten converged strict fixed points, all with interior producers (z_start 0.33-0.71 at their own W_R mass): OVERLAP,
  carried by four (M* = 1.43e13-1.95e13 GeV, sigma 4.74-15.1; L-II-U|H1; X-parity P); FIXED-POINT-CANDIDATES (the cells
  alone do not reach sigma_hi). X-parity P OVERLAP (n 5), P o Z2^L MARGINAL (n 5).

### Reading (secs. 3.3 and 6)

- **EDGE-ROBUST; qualifier "edge-robust at z_tail = 2 and 1".** With no stage beyond z_start = 2 allowed to supply more
  than half of a pass (Test BAU-E's standard, under which Test BAU's own pass was certified), doublet-content spectra
  still make the baryon asymmetry with their leptogenesis at their own link W_R mass and have sigma >= sigma_hi: up to
  35 in a cell and 25 at an exact fixed point, the fixed points at 1.26e13-2.32e13 GeV. At z_tail = 1 the same holds
  through four exact fixed points whose producers are relativistic at the start of the history (z_start <= 0.71).
- Test S-nu's Observation 2 caveat is retired: its OVERLAP does not rest on producers between z_start = 2 (or 1) and 3.
  Test S-nu's P_U SUPERSELECTED stands under X-parity P, with its other caveats (kinematics, not dynamics; the input
  count does not fall; brane-localised X terms; the moduli of K and tunnelling; T0 at the W_R mass; Test BAU-L's scope).
- The carriers themselves do not survive: none stays strict at z_tail 2 or 1, because their producers become tail
  stages. The OVERLAP survives through new passes at the new edge and through fixed points: six interior ones at
  z_tail = 2, and all four at z_tail = 1.

### Observations (recorded; the verdict stands)

1. **The new edge.** The polish again drives the producer to the edge (70 of 76 strict passes within 0.02 below
   z_tail = 2). The head does not rest on that edge alone: 6 of the 20 entries at or above sigma_hi are interior
   (z_start < 1.9), and at z_tail = 1 the four fixed points at or above sigma_hi have z_start <= 0.71.
2. **The lowest W_R mass.** Grid point 7 (9.47e12 GeV) has no strict pass at z_tail = 2 or 1 (Test S-nu found 15 at
   z_tail = 3). The stricter rule removes the passes at the lowest W_R mass; the OVERLAP is carried at 1.26e13-2.32e13
   GeV.
3. **X-parity P o Z2^L.** Under the stricter rule only fixed points below sigma_hi remain (MARGINAL at both
   thresholds). This agrees with Test S-nu's Observation 1 (its P o Z2^L OVERLAP rested on one cell entry): P_U
   SUPERSELECTED is now cited under X-parity P only.
4. **Grid point 2 (added by the referee's M2).** At z_tail = 2 it contributes 3 cell-consistent entries (best sigma
   1.14) and no entry at or above sigma_hi, so the head does not depend on it. At z_tail = 1 one of the four fixed points
   at or above sigma_hi started there.

### Deviations

- None from the frozen rules. Below the marker, before the run: the freeze record's time was corrected
  (20:40 -> 20:15). The orchestrator's keep-awake helper held the machine awake from 20:20 until the run ended; the run
  was not interrupted (its stage times and the kappa tables add up to its wall time).
