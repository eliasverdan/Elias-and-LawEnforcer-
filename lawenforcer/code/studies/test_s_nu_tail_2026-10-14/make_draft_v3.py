"""Protocol draft v3 of Test S-nu-T: draft v2 (NOTES/protocol_draft_v2.txt, 2795708e..., the text the referee reviewed)
with the referee's findings (NOTES/referee_report.txt) applied as the orchestrator's dispositions say
(NOTES/referee_disposition.txt): M1, M2 (grid point 2 added), S1-S7, N1-N9, N11, N12 (N10 is in freeze_tst.py).
protocol_draft_v2.txt -> protocol_draft_v3.txt.  Written by the builder, 14 Oct.  Every anchor must occur exactly once
in v2 and in the text at the moment it is replaced; the result is ASCII with LF line ends, "NOT FROZEN." once and the
marker line once."""
import hashlib
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
raw = (HERE / 'protocol_draft_v2.txt').read_bytes()
assert hashlib.sha256(raw).hexdigest().startswith('2795708e'), 'protocol_draft_v2.txt is not the refereed v2'
src = raw.decode('ascii')
assert '\r' not in src
R = []

# ---- header: refereed, dispositions, v3 ----------------------------------------------------------------------------
R.append(("""throughout, with the recorded threshold z_tail = 1 in stage B as well as stage A (D2); the priors (sec. 5) are the
orchestrator's. NOT FROZEN. At the freeze this text is copied to SR/RESULTS_2026-10-14_testS-nu-T_tail_rule.md and
frozen at the prefix sha256 recorded below the marker and in tst_common.EXPECTED_SHA. Everything above the marker line at
the end is frozen at the freeze; results are appended below it, verdict first, deviations recorded there.
SR = spectral_route_2026-09/, NOTES = SR/notes/test_s_nu_tail_2026-10-14/.*""",
"""throughout, with the recorded threshold z_tail = 1 in stage B as well as stage A (D2); the priors (sec. 5) are the
orchestrator's (draft v2, NOTES/protocol_draft_v2.txt). Draft v2 was then refereed (NOTES/referee_report.txt: FREEZE
AFTER FIXES). Every finding was adopted, with the dispositions in NOTES/referee_disposition.txt (written by the
orchestrator); among them D4 and D14 changed (grid point 2 added to the re-search, referee M2). The builder implemented
the fixes in the scripts and in this text (draft v3, made from v2 by NOTES/make_draft_v3.py); "(referee M2)" and the
like mark the places. NOT FROZEN. At the freeze this text is copied to SR/RESULTS_2026-10-14_testS-nu-T_tail_rule.md
and frozen at the prefix sha256 recorded below the marker and in tst_common.EXPECTED_SHA. Everything above the marker
line at the end is frozen at the freeze; results are appended below it, verdict first, deviations recorded there.
SR = spectral_route_2026-09/, NOTES = SR/notes/test_s_nu_tail_2026-10-14/.*"""))

# ---- sec. 0.1 ----------------------------------------------------------------------------------------------------------
R.append(("""  z_start = 2.063-2.832 (interior; the other four at 2.95-2.98). Since the tail threshold enters the frozen evaluator
  only through the tail set, the OVERLAP survives the threshold 2.9 (Test BAU caveat 1's interior restriction) and 3/1.4
  (the classification at the cold edge of H1's band) without a new evaluation. It is not settled at Test BAU-E's
  thresholds 2 and 1, at which every carrier's producer becomes a tail stage.""",
"""  z_start = 2.063-2.832 (interior; the other four at 2.95-2.98). Since the tail threshold enters the frozen evaluator
  only through the tail set, the OVERLAP survives the threshold 2.9 (the edge of Test BAU caveat 1's interior count) and
  3/1.4 (the builder's reading of the classification at the cold edge of H1's band, not a rule in Test BAU's text)
  without a new evaluation (referee N1, N2). It is not settled at Test BAU-E's thresholds 2 and 1, at which every
  carrier's producer becomes a tail stage."""))

R.append(("""  Test BAU-L's search finds at Test S-nu's grid points 3-7 and their exact fixed points, or among Test S-nu's carriers?""",
"""  Test BAU-L's search finds at Test S-nu's grid points 2-7 and their exact fixed points, or among Test S-nu's carriers?"""))

R.append(("""  grid points 3-7 with z_tail = 2, and z_tail = 1 recorded); the decisive stage (Test S-nu's cells, sigma and fixed-point""",
"""  grid points 2-7 with z_tail = 2, and z_tail = 1 recorded); the decisive stage (Test S-nu's cells, sigma and fixed-point"""))

R.append(("""  its fixed-point thresholds (its sec. 1.6) hold unchanged: an L1-consistent strict pass in the cell of grid point 4-7
  always has sigma >= sigma_hi, one in the cell of grid point 3 almost always (band (1.90, 6.60]), and a converged strict
  fixed point at M* <= 2.407e13 GeV always. So the head is decided by whether strict passes of the stricter rule exist
  and are L1-consistent below about 2.4e13 GeV; the leptogenesis search under the stricter rule, not the sigma
  arithmetic, is what the run measures.""",
"""  its fixed-point thresholds (its sec. 1.6) hold unchanged: an L1-consistent strict pass in the cell of grid point 4-7
  always has sigma >= sigma_hi, one in the cell of grid point 3 almost always (band (1.90, 6.60]), one in the cell of
  grid point 2 for some spectra (band (0.81, 2.82]: when M_eff^2/sum M^2 <~ 0.62, referee M2), and a converged strict
  fixed point always when M* <= 2.407e13 GeV, possibly up to 2.969e13 GeV, never above. So the head is decided by
  whether strict passes of the stricter rule exist and are L1-consistent below about 2.4e13 GeV (possibly up to
  3.0e13 GeV); the leptogenesis search under the stricter rule, not the sigma arithmetic, is what the run measures."""))

# ---- sec. 0.2 ----------------------------------------------------------------------------------------------------------
R.append(("""  4. development runs (sec. 6 of the build report): tst_controls.py with TST_DRY=1, whose control T3 re-evaluates the 42
     recorded carriers at the frozen rule (z_tail = 3, x = 1) and reproduces Test S-nu's published numbers exactly (the
     one evaluation of T0 spectra before the freeze; no new number; it also prints the dominant state's z_start at each
     carrier's W_R mass under the frozen rule: cells 2.999977-3.000000, fixed points 2.063484-2.975240, as sec. 1.4);""",
"""  4. development runs (secs. 6 and 10 of the build report): tst_controls.py with TST_DRY=1, whose control T3
     re-evaluates the 42 recorded carriers at the frozen rule (z_tail = 3, x = 1) and reproduces Test S-nu's published
     numbers exactly, their sigma included (the one evaluation of T0 spectra before the freeze; no new number; it also
     prints the dominant state's z_start at each carrier's W_R mass under the frozen rule: cells 2.999977-3.000000, fixed
     points 2.063484-2.975240, as sec. 1.4);"""))

R.append(("""  development logs' verdict lines; it saw no evaluation of a T0 spectrum under a varied tail rule or temperature.
- **Not computed before the freeze:** any evaluation of a T0 spectrum at a tail threshold other than 3 or at moved
  starting temperatures; any T0 search with a varied tail rule.""",
"""  development logs' verdict lines; it saw no evaluation of a T0 spectrum under a varied tail rule or temperature. It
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
  starting temperatures; any T0 search with a varied tail rule."""))

# ---- rule 4 (S1, S6, S7, N6, N9, N12, M1) --------------------------------------------------------------------------
R.append(("""4. **INCONCLUSIVE, INCOMPLETE, INVALID.** A failed control, a pin that differs at the start of the run, a failed R0 (a
   mismatch, or an R0 job that fails or does not restore its state), a carrier not reproduced at z_tail = 3 in stage A,
   or a failed deduction check in stage A (a carrier whose tail set is unchanged but whose evaluation differs from its
   z_tail = 3 evaluation: by sec. 1.4 impossible unless the code or the runtime misbehaves) gives "Test S-nu-T:
   INCONCLUSIVE (controls: ...)" and nothing after it runs. A cone job at the decisive threshold that
   fails or does not restore its state, or a fixed-point search at the decisive threshold with a worker that does not
   restore its state, gives "Test S-nu-T: INCOMPLETE (...)" and no label; a failed job at the recorded threshold is
   recorded (that threshold's label is not computed). A search evaluation that raises or returns non-finite heavy masses
   ends that chart point's search with status 'error'; a detail evaluation at M* that disagrees with the converged step
   counts as an error; any error turns an EDGE-DEPENDENT head into INCONCLUSIVE (sec. 3.1). A crash of the script (a crash
   of the fixed-point search at the decisive threshold included; Test S-nu called that INCOMPLETE) is INVALID; its log is
   kept. A crash of the decisive stage at the recorded threshold is recorded ("NOT COMPUTED (crashed)").""",
"""4. **INCONCLUSIVE, INCOMPLETE, INVALID.** A failed control, a pin that differs at the start of the run, a failed R0 (a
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
   new test (referee S7)."""))

# ---- rule 6 (the new development switches) ----------------------------------------------------------------------------
R.append(("""   thresholds; TST_SYNTH_EMPTY=1 removes every strict pass and carrier from the decisive stage; TST_SYNTH_R0_FAIL=1 and
   TST_SYNTH_REPRO_FAIL=1 perturb the R0 reference and one carrier's record in memory; TST_SYNTH_JOB_FAIL=j makes job j
   raise in its worker; TST_SYNTH_FP_ERROR=1 makes every evaluation of the first searched chart point raise. So no T0
   evaluation under a varied tail rule exists before the freeze.""",
"""   thresholds; TST_SYNTH_EMPTY=1 removes every strict pass and carrier from the decisive stage (TST_SYNTH_EMPTY=B: the
   strict passes of stage B only, the carriers kept); TST_SYNTH_R0_FAIL=1 and TST_SYNTH_REPRO_FAIL=1 perturb the R0
   reference and one carrier's record in memory; TST_SYNTH_JOB_FAIL=j makes job j raise in its worker;
   TST_SYNTH_FP_ERROR=1 makes every evaluation of the first searched chart point raise; TST_SYNTH_A_ERROR=1 makes every
   stage-A evaluation at the decisive threshold raise (referee S1). So no T0 evaluation under a varied tail rule exists
   before the freeze."""))

# ---- sec. 1.1 (N3) ------------------------------------------------------------------------------------------------------
R.append(("""  TAIL_M). Tail stages count in R_hi; a pass needs R_core,lo >= R_thr/2 over the non-tail stages (tail stages "supply at
  most half"). The rule exists because a state that is non-relativistic at the declared start of the history (z_start >
  3) produces an asymmetry exponentially sensitive to the idealised starting temperature (H1: the thermal abundance at
  T_g = M_WR/13; H2: instantaneous reheating to T_RH), and because near M_WR the state is not a clean Yukawa state.""",
"""  TAIL_M). Tail stages count in R_lo and R_hi (referee N3); a pass needs R_core,lo >= R_thr/2 over the non-tail stages
  (tail stages "supply at most half"). The rule exists because a state that is non-relativistic at the declared start of
  the history (z_start > 3) produces an asymmetry exponentially sensitive to the idealised starting temperature (H1: the
  thermal abundance at T_g = M_WR/13; H2: instantaneous reheating to T_RH), and because near M_WR the state is not a
  clean Yukawa state."""))

# ---- sec. 1.5 (N1, N2, N11) ------------------------------------------------------------------------------------------------
R.append(("""  edge, and the mildest principled threshold the record does not settle (sec. 1.4).
- **Recorded threshold z_tail = 1** [D2]: Test BAU-E's E1-1 (a factor 3 stricter), in stage B and stage A.
- **Stage A's columns** [D7]: z_tail = 3 (the reproduction), 2.9 (Test BAU caveat 1), 3/1.4 = 2.142857 (H1's band edge),
  2, 1.""",
"""  edge, and the mildest principled threshold the record does not settle (sec. 1.4). Its information content is low (the
  7 carriers that survive 3/1.4 have producers 3-5 % above it, and the re-search polishes straight to z_start -> 2 from
  below); z_tail = 1 carries more, and the qualifier of sec. 3.3 is graded by it (referee N11).
- **Recorded threshold z_tail = 1** [D2]: Test BAU-E's E1-1 (a factor 3 stricter), in stage B and stage A.
- **Stage A's columns** [D7]: z_tail = 3 (the reproduction), 2.9 (the edge of Test BAU caveat 1's interior count: caveat
  1 restricts the producer to z_start < 2.9, while TAIL_Z = 2.9 makes stages beyond 2.9 tail stages that may still
  supply up to half; the survival of sec. 1.4 holds under both, since those 21 carriers have no state in (2.9, 3];
  referee N1), 3/1.4 = 2.142857 (the builder's reading of the classification at the cold edge of H1's band, not a rule
  in Test BAU's text; referee N2), 2, 1."""))

# ---- sec. 1.6 (M2, N4, D14) -------------------------------------------------------------------------------------------
R.append(("""- Test S-nu's grid points 3-7 and their typed inputs, the cells of all eight grid points, the cap, H2's scaled T_RH, the""",
"""- Test S-nu's grid points 2-7 and their typed inputs, the cells of all eight grid points, the cap, H2's scaled T_RH, the"""))

R.append(("""  L-II-Y) and scan seeds (S_A = 20260930400000, S_B = 20260930900000) [decision D5]: the Sobol designs are those
  of Test S-nu, so stage B is a paired comparison and stage R0 an exact reproduction.
- Not re-run [decision D14]: grid points 0-2 (no run-1 carrier started there; sec. 2.3) and Test S-nu's recorded
  variant H2-FIXED (a question about D2, not about the tail rule).""",
"""  L-II-Y) and scan seeds (S_A = 20260930400000, S_B = 20260930900000) [decision D5]: the Sobol designs, the
  fail-objective polishes and the calibration draws are Test S-nu's, while the pass-objective polishes follow the new
  threshold (they start from the top J_pass points under the new core mask and end elsewhere), so stage B is paired
  with Test S-nu only in part and no paired statistic is computed (referee N4); stage R0 is an exact reproduction.
- Not re-run [decision D14]: grid points 0-1 (sec. 2.3: a fixed point started there reaches M_A = 2.407e13 GeV only at
  M*/M_k <= 0.67 (grid point 1) or <= 0.53 (grid point 0), against a run-1 minimum of 0.72; grid point 2, omitted in
  draft v2, is re-searched, referee M2) and Test S-nu's recorded variant H2-FIXED (a question about D2, not about the
  tail rule)."""))

# ---- sec. 2.2 (S1, N5) ------------------------------------------------------------------------------------------------
R.append(("""- **Recorded per threshold:** the carriers that stay strict (with their sigma), the carriers whose tail set is
  unchanged, and the deduction check of sec. 1.4 (each of those reproduces the TAIL_Z = 3 evaluation exactly; a failure
  ends the run INCONCLUSIVE, rule 4).
- **Recorded per temperature:** the carriers that stay strict and whether the classification held (the tail set equal to
  the TAIL_Z = 3 one); the TEMPERATURE label: TEMPERATURE-ROBUST iff some carrier with sigma >= sigma_hi is a strict pass
  at every factor in {1/1.4, 1, 1.4} (Test BAU-E's rule), else TEMPERATURE-FRAGILE; the counts at those three factors and
  at all five; the same per history (Test BAU-E states its label per history; here H1 carries 38 carriers, H2 4).""",
"""- **Recorded per threshold:** the carriers that stay strict (with their sigma), the carriers whose tail set is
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
  at all five; and overall, some carrier in either history (an OR that Test BAU-E did not use; referee N5)."""))

# ---- sec. 2.3 (M2, S5) ------------------------------------------------------------------------------------------------
R.append(("""- Grid points 3-7 [D4], eight cone jobs each (Test S-nu's tasks: four cards, two histories, Test BAU-L's sizes and seeds,
  cap f_max w_k), with TAIL_Z = 2, and the same 40 jobs with TAIL_Z = 1 (recorded) [D2]; one pool of eight worker
  processes, longest first. Every job returns whether its worker restored the tail rebinding, the M_WR rebinding and
  Test BAU-L's overrides.
- Why grid points 3-7 (Test S-nu run 1's record): every cell carrier lies there and every strict fixed point with sigma
  >= sigma_hi started there (k3 3, k4 3, k5 6, k6 7, k7 6); every strict fixed point started at grid points 0-2
  converged at M* >= 2.91e13 GeV, above the 2.407e13 GeV where a fixed point reaches sigma_hi; the cells of grid points
  0-1 cannot reach sigma_hi (fact (v)), and grid point 2's best run-1 cell entry had sigma 1.26.""",
"""- Grid points 2-7 [D4; grid point 2 added after the referee, M2], eight cone jobs each (Test S-nu's tasks: four cards,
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
  cannot show. No head depends on it."""))

# ---- sec. 2.4 (N6, S1, S2, N7) ------------------------------------------------------------------------------------------
R.append(("""- **The carriers** that stay strict at the threshold (stage A), with their recorded sigma and their link-cap row (the
  cell's (0, 0, sqrt(8 x 1.25) M_k) or (0, 0, sqrt(8) M*)).
- **The decisive set** [D9]: the cell-consistent entries, the converged strict fixed points and the carriers that stay
  strict, together. Test S's label rule (its sec. 3.1, thresholds inclusive; FULL with the smallest link-cap row; S1
  read from Test S's controls run 1) on the decisive set gives the threshold's label; the same per X-parity.""",
"""- **The carriers** that stay strict at the threshold (stage A), with their sigma (recomputed with Test S-nu's sigma_row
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
  fixed point, enters the union twice; no label changes (referee N7)."""))

# ---- sec. 2.5 (S4, S5) ------------------------------------------------------------------------------------------------
R.append(("""  Test BAU-E's count; overall and among those with sigma >= sigma_hi), the per-grid-point summaries, the grid-short
  counts and the search statuses.
- Stage A's tables and the TEMPERATURE label (sec. 2.2).""",
"""  Test BAU-E's count; overall and among those with sigma >= sigma_hi), the producer z_start profile (sec. 2.3), the
  per-grid-point summaries, the grid-short counts and the search statuses.
- **CELL-ONLY** (printed): the union is OVERLAP or FULL while no converged strict fixed point and no carrier reaches
  sigma_hi (among the rows Test S's rule counts): the head rests on the cells' tolerance (Test S-nu Observation 1;
  referee S4). Test S-nu's FIXED-POINT-FRAGILE (the cells' label is OVERLAP or FULL and the fixed points' label is not)
  and FIXED-POINT-CANDIDATES (the reverse) are printed when set.
- Stage A's tables, its evaluation errors per column and the TEMPERATURE labels (sec. 2.2)."""))

# ---- sec. 3.1 (S1, S2) ------------------------------------------------------------------------------------------------
R.append(("""- **EDGE-ROBUST:** the label at z_tail = 2 is OVERLAP or FULL.
- **EDGE-DEPENDENT:** the label at z_tail = 2 is MARGINAL, FAIL or EMPTY, no strict pass is unresolved (Test S-nu's
  grid-short rule) and no search evaluation failed.
- **INCONCLUSIVE (grid short | search errors | grid short; search errors):** the label is MARGINAL, FAIL or EMPTY and
  some strict pass is unresolved or some search evaluation failed (the computed label recorded: "labels computed (not a
  verdict)"). INCONCLUSIVE (S1) if Test S's S1 conditions failed (not expected).""",
"""- **EDGE-ROBUST:** the label at z_tail = 2 is OVERLAP or FULL (a FULL is printed "OVERLAP (FULL condition met)",
  sec. 2.4).
- **EDGE-DEPENDENT:** the label at z_tail = 2 is MARGINAL, FAIL or EMPTY, no strict pass is unresolved (Test S-nu's
  grid-short rule) and no search evaluation failed (a carrier's stage-A evaluation at z_tail = 2 included; rule 4,
  referee S1).
- **INCONCLUSIVE (grid short | search errors | grid short; search errors):** the label is MARGINAL, FAIL or EMPTY and
  some strict pass is unresolved or some search evaluation (or stage-A evaluation at z_tail = 2) failed (the computed
  label recorded: "labels computed (not a verdict)"). INCONCLUSIVE (S1) if Test S's S1 conditions failed (not
  expected)."""))

# ---- sec. 3.2 ------------------------------------------------------------------------------------------------------------
R.append(("""- The label at z_tail = 1 (its head as if it were decisive), the X-parity labels, cells alone, fixed points alone, the
  interior counts, stage A's counts per threshold and temperature, the TEMPERATURE label.""",
"""- The label at z_tail = 1 (its head as if it were decisive), the X-parity labels, cells alone, fixed points alone, the
  flags (sec. 2.5), the interior counts, the producer z_start profiles, stage A's counts and evaluation errors per
  threshold and temperature, the TEMPERATURE labels (per history and overall)."""))

# ---- sec. 3.3 (M1, the referee's exact text with grid points 2-7; N11 grading) ---------------------------------------
R.append(("""- No frozen label is changed. Test S-nu's P_U SUPERSELECTED stands; this test attaches a qualifier to its citation:
  "edge-robust at z_tail = 2" (EDGE-ROBUST) or "at Test BAU's frozen tail threshold only; edge-dependent at z_tail = 2"
  (EDGE-DEPENDENT).""",
"""- No frozen label is changed. Test S-nu's P_U SUPERSELECTED stands; this test attaches a qualifier to its citation:
  "edge-robust at z_tail = 2" (EDGE-ROBUST); "robust down to z_tail = 3/1.4 (record, sec. 1.4); edge-dependent at
  z_tail = 2 within a re-search of grid points 2-7" (EDGE-DEPENDENT); "robust down to z_tail = 3/1.4 (record, sec. 1.4);
  z_tail = 2 undecided (Test S-nu-T <head>)" (INCONCLUSIVE, INCOMPLETE, INVALID).
- The EDGE-ROBUST qualifier is graded by the recorded threshold (referee N11): "edge-robust at z_tail = 2 and 1" when
  the label at z_tail = 1 is OVERLAP or FULL; otherwise "edge-robust at z_tail = 2 (z_tail = 1: <label>)", with <label>
  the label at z_tail = 1, or NOT COMPUTED. <head> is the head word (INCONCLUSIVE, INCOMPLETE or INVALID) without its
  parenthesis. The qualifier is printed in the verdict line after "reading:" for every head, and in the two start-up
  abort messages of rule 4 (referee M1)."""))

# ---- sec. 3.4 (the verdict line of the code) ----------------------------------------------------------------------------
R.append(("""\"Test S-nu-T: <head> (z_tail 2: Test S's rule on the L1-consistent strict passes of the re-search at k3-k7 and the
carriers that stay strict: <label> [n entries at {k: n, 'fixed points': n, 'carriers': n}, sigma min/median/max, link-cap
sigma, capped n, excluded n]) ; X-parity P: <label> (n) ; X-parity P o Z2^L: <label> (n) ; cells alone <label> (n) ; fixed
points: <label> (n converged strict fixed points, sigma max ; n converged of m searched, ..., statuses) ; interior
(producer z_start < 1.9 at its W_R mass): n of N (sigma >= sigma_hi: n of N) ; grid: <Test S-nu's per-grid-point text> ;
z_tail 1 (recorded): <label> (n, sigma max ; cells n, fixed points n, carriers n ; grid short ; search errors) ; carriers
(Test S-nu run 1: 42, 42 with sigma >= sigma_hi) strict at z_tail 3 / 2.9 / 2.14286 / 2 / 1: n / n / n / n / n (tail set
unchanged: n / ... ; deduction check PASS|FAIL) ; temperatures (classification held): TEMPERATURE-ROBUST|FRAGILE [H1 <label>
(n of 38), H2 <label> (n of 4)] (strict at x/1.4..x1.4: n of 42 ; at x/2..x2: n of 42) ; R0 PASS (n exact points, max
deviation d) ; reproduction PASS (42 carriers, max deviation d) ; grid short: yes|no (...) ; search errors: n ; reading:
<sec. 6>" [; labels computed (not a verdict): <label>] [; DETAIL-DISAGREES (n)]. "Test S-nu-T: INCONCLUSIVE (controls:
...)" and "Test S-nu-T: INCOMPLETE (...)" as rule 4.""",
"""\"Test S-nu-T: <head> (z_tail 2: Test S's rule on the L1-consistent strict passes of the re-search at k2-k7 and the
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
..." as rule 4."""))

# ---- sec. 4 (T3 sigma, S5 evidence, S2T) ----------------------------------------------------------------------------
R.append(("""  points also through the search's evaluation (tst_fp_job) and Test S-nu's frozen tsn_fp_job (field for field equal);
  the same for the synthetic carriers of Test S-nu's dry run 14. Only already published numbers are reproduced.""",
"""  points also through the search's evaluation (tst_fp_job) and Test S-nu's frozen tsn_fp_job (field for field equal);
  every carrier's sigma recomputed with Test S-nu's sigma_row (Test S's pins, primary chain) equals the recorded sigma
  and flag (1e-12; the check of rule 4, referee N6); the same for the synthetic carriers of Test S-nu's dry run 14 (with
  Test S's synthetic pins). Only already published numbers are reproduced."""))

R.append(("""- **S2T the logic on hand-built cases:** the head (9 cases); Test S's rule on unions of cells, fixed points and carriers
  (8 cases and the X-parity split); stage A's summary (reproduction, counts, the deduction check, the TEMPERATURE label,
  the classification check, each with a broken copy refused); the interior count; the verdict line (7 cases); the R0
  comparison on Test S-nu's synthetic checkpoint (itself passes; four broken copies refused); the carrier comparison (two
  broken copies refused).""",
"""- **S2T the logic on hand-built cases:** the head (9 cases); Test S's rule on unions of cells, fixed points and carriers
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
  The run records the profile of sec. 2.3 at both thresholds."""))

# ---- sec. 5 (S3; the probabilities kept) ----------------------------------------------------------------------------
R.append(("""| TEMPERATURE-ROBUST | 70 % |""",
"""| TEMPERATURE-ROBUST (overall: some carrier in either history, sec. 2.2) | 70 % |"""))

R.append(("""asymmetry falls roughly in proportion; the cell carriers' R_lo of 5-23 and the interior fixed points' 4.3-5.6 leave room.
The carriers themselves mostly lose their producer to the tail.)""",
"""asymmetry falls roughly in proportion; the cell carriers' R_lo of 1.06-14.9 (5.1-14.9 for the L-II-U H1 cells at k3-k6,
2.0-4.7 at k7, 14.0 and 1.06 for the two H2 cells, 1.21 for the L-II+ cell; the two below 1.47 would not survive a 2/3
scaling) and the interior fixed points' 4.3-5.6 leave room. The carriers themselves mostly lose their producer to the
tail.)

The probabilities were written before the referee's report and before the scope change of M2 (grid point 2 added to
the re-search, which can only add strict passes); they are kept. The R_lo figures of the reasoning were corrected after
the referee (S3)."""))

# ---- sec. 6 (M1, M2) ------------------------------------------------------------------------------------------------------
R.append(("""  threshold at Test S-nu's grid points 3-7, finds, the continuations of their chart points to a W_R mass where the link
  holds, and Test S-nu's carriers at their own W_R mass. The search maximises the asymmetry, not the link. The scope is
  Test BAU-L's (minimal doublet content, c_M = 0, real vt, the two histories) and Test S-nu's (T0 at the W_R mass, D2).""",
"""  threshold at Test S-nu's grid points 2-7, finds, the continuations of their chart points to a W_R mass where the link
  holds, and Test S-nu's carriers at their own W_R mass; grid points 0-1 are not re-searched (sec. 2.3). The search
  maximises the asymmetry, not the link. The scope is Test BAU-L's (minimal doublet content, c_M = 0, real vt, the two
  histories) and Test S-nu's (T0 at the W_R mass, D2)."""))

R.append(("""  the recorded z_tail = 1 also OVERLAP, the OVERLAP survives a rule stricter by a factor 3.
- **EDGE-DEPENDENT.** Under z_tail = 2 no L1-consistent strict pass that the search finds, and no carrier, reaches
  sigma_hi: the OVERLAP needs producers with 2 < z_start <= 3. Since the record already shows survival at 2.9 and 3/1.4
  (sec. 1.4), it needs producers at 2 < z_start <= 2.14 at their link mass. Test S-nu's verdict stands under its frozen
  rules; it is cited as "OVERLAP at Test BAU's frozen tail threshold; edge-dependent at z_tail = 2". The negative is
  search-limited.
- **INCONCLUSIVE.** As in Test S-nu: an unresolved pass may be L1-consistent below the search's reach, or a search
  evaluation failed; an EDGE-DEPENDENT label does not cover them.
- **Stage A.** A carrier strict at z_tail = 2 or 1 is a pass of that rule at its own W_R mass (it enters the decisive
  set). A carrier lost there says only that this spectrum rests on its producer. The TEMPERATURE label says whether the
  carriers depend on their declared starting temperature to within x/1.4.""",
"""  the recorded z_tail = 1 also OVERLAP, the OVERLAP survives a rule stricter by a factor 3 (the qualifier then reads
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
  and overall, whether the carriers depend on their declared starting temperature to within x/1.4."""))

# ---- sec. 7 (scripts; budget with grid point 2) ------------------------------------------------------------------------
R.append(("""  evaluation, fixed-point evaluation); the carriers and their reproduction; R0's reference; the fixed-point loop; the
  union, the head, the interior count, the verdict line.""",
"""  evaluation, fixed-point evaluation); the carriers, their reproduction and their sigma check; R0's reference; the
  fixed-point loop; the union (the FULL condition reported as OVERLAP), the head, the flags, the interior count, the
  producer z_start profile, the qualifier, the verdict line."""))

R.append(("""- Budget (estimates, not rules; Test S-nu run 1's job seconds at grid points 3-7, eight busy workers): stage B 57,306
  CPU-s per threshold (about 2.0-2.3 h wall on eight workers; the five L-II H1 jobs of 2,670-2,900 s set the packing), so
  about 4.0-4.5 h for the two thresholds; stage R0 about 48 min (its longest job 2,896 s); stage A about 1,000 CPU-s (2-3
  min); the kappa tables about 6 min; the decisive stages and searches a few minutes each (Test S-nu run 1: 238 chart
  points, 1024 evaluations, 323 s). In all about 5.5-6 h wall (about 37 h CPU); about 3.2-3.6 h (about 21 h CPU)
  without the recorded threshold in stage B. Job times under a stricter rule are not measured before the freeze.
  Controls about 3-4 min (dry runs: 2.7-3.6 min).""",
"""- Budget (estimates, not rules; Test S-nu run 1's job seconds at grid points 2-7, eight busy workers): stage B 68,778
  CPU-s per threshold (57,306 at grid points 3-7 and 11,472 at grid point 2, referee M2; about 2.4-2.7 h wall on eight
  workers; the six L-II H1 jobs of 2,670-2,900 s set the packing), so about 4.8-5.4 h for the two thresholds; stage R0
  about 48 min (its longest job 2,896 s); stage A about 1,000 CPU-s (2-3 min); the kappa tables about 6 min; the
  decisive stages and searches a few minutes each (Test S-nu run 1: 238 chart points, 1024 evaluations, 323 s). In all
  about 6.3-6.9 h wall (about 43 h CPU); about 3.6-4.1 h (about 24 h CPU) without the recorded threshold in stage B. Job
  times under a stricter rule are not measured before the freeze. Controls about 3-4 min (dry runs: 2.7-3.6 min)."""))

out = src
for old, new in R:
    n0, n = src.count(old), out.count(old)
    assert n0 == 1 and n == 1, (n0, n, old[:120])
    out = out.replace(old, new)
assert out.count('NOT FROZEN.') == 1
assert out.count('(Results follow below; nothing above this line was edited after the run.)') == 1
assert out.endswith('(Results follow below; nothing above this line was edited after the run.)\n')
assert '\r' not in out and '\t' not in out
out.encode('ascii')
(HERE / 'protocol_draft_v3.txt').write_bytes(out.encode('ascii'))
long_lines = [i + 1 for i, ln in enumerate(out.split('\n')) if len(ln) > 124]
left = [ln.strip()[:100] for ln in out.split('\n') if '3-7' in ln]
print('anchors applied: %d ; lines %d ; bytes %d ; lines over 124 characters: %s'
      % (len(R), out.count('\n'), len(out), long_lines))
print('remaining "3-7" lines (intended: the carriers lie at grid points 3-7):')
for x in left:
    print('   ' + x)
print('protocol_draft_v3.txt sha256 %s' % hashlib.sha256(out.encode('ascii')).hexdigest())
