"""protocol_draft_v6.txt from protocol_draft_v5.txt: the author's decisions on referee r3 (m1-m6, the accepted
reading and estimate), the real-run driver, the dry runs 22-26.  Each replacement must match exactly once.  The driver
tests' numbers come from drive_tests_text.txt (written by the builder after the tests) when it exists."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import io
import os
import sys

N = str(_REPO / "code/studies/test_mj_2026-10-01")
S = os.path.dirname(os.path.abspath(__file__))
src = io.open(os.path.join(N, 'protocol_draft_v5.txt'), 'r', encoding='ascii', newline='').read()
assert '\r' not in src
MARK = '(Results follow below; nothing above this line was edited after the run.)'
assert src.count(MARK) == 1

TESTS = os.path.join(S, 'drive_tests_text.txt')
tests = {}
if os.path.exists(TESTS):
    cur = None
    for ln in io.open(TESTS, 'r', encoding='ascii').read().split('\n'):
        if ln.startswith('@@'):
            cur = ln[2:].strip()
            tests[cur] = []
        elif cur is not None:
            tests[cur].append(ln)
    tests = {k: '\n'.join(v).rstrip('\n') for k, v in tests.items()}
INV = tests.get('INVENTORY', '      [DRIVER TESTS: filled in by the builder.]')
BUD = tests.get('BUDGET', '    [DRIVER TEST TIMINGS: filled in by the builder.]')

R = []


def rep(old, new):
    R.append((old, new))


# ---- header ----------------------------------------------------------------------------------------------------------
rep("""(`notes/test_mj_2026-10-01/build_report.txt`: the design issues I-1 to I-17 and the referee's rounds in its secs. 3,
9-12). This draft (v5) carries the author's decisions on the referee's round 1 (`notes/test_mj_2026-10-01/referee_r1.txt`:
C1-C3, M1-M3, m1-m12) and round 2 (`referee_r2.txt`: C1, M1-M3, m1-m10): the test is an existential map over the
admissible declarations with frozen robustness qualifiers; the seesaw target is the least-admixed pass's own
third-family type-I share T_33, with the heaviest-RH-neutrino reading T_M3 recorded as the variant VM3; both truncation
readings of f_L are in the map; and on the FAIL path every map cell is censused, so that a JOINT-FAIL certifies the
existential claim. Lines marked [BUILDER'S READING] say how the builder implemented a
decision where its text left a detail open; [ACCEPTED READING] marks those the author has confirmed (6 October 2026),
with I-17 (the anchor's continuation, sec. 1.1), the scheduling hint (sec. 6), the qualifier Q7, the target T_33 and the
revised priors.""",
    """(`notes/test_mj_2026-10-01/build_report.txt`: the design issues I-1 to I-17 and the referee's rounds in its secs. 3,
9-13). This text (v6, final before the freeze) carries the author's decisions on the referee's round 1
(`notes/test_mj_2026-10-01/referee_r1.txt`: C1-C3, M1-M3, m1-m12), round 2 (`referee_r2.txt`: C1, M1-M3, m1-m10) and
round 3 (`referee_r3.txt`: READY; m1-m6): the test is an existential map over the admissible declarations with frozen
robustness qualifiers; the seesaw target is the least-admixed pass's own third-family type-I share T_33, with the
heaviest-RH-neutrino reading T_M3 recorded as the variant VM3; both truncation readings of f_L are in the map; on the
FAIL and INCONCLUSIVE paths every map cell is censused, so that a JOINT-FAIL certifies the existential claim; and the
real run is driven by `scripts/msj_drive.py` (sec. 6). [ACCEPTED READING] marks a detail the decisions left open, as
the builder implemented it and the author confirmed it (6 October 2026), with I-17 (the anchor's continuation, sec.
1.1), the scheduling hint (sec. 6), the qualifier Q7, the target T_33, the revised priors and T_u3's record convention
(sec. 0.3); C-thr's estimate is an [ACCEPTED ESTIMATE].""")

# ---- rule 0.2 ----------------------------------------------------------------------------------------------------------
rep("""   'TO_BE_FROZEN', and every real run refuses to start. The sha256 of the three scripts at the freeze is recorded with the
   results; any later change of a script is a deviation (m11).""",
    """   'TO_BE_FROZEN', and every real run refuses to start. The sha256 of the four scripts (`msj_common.py`,
   `msj_controls.py`, `msj_run.py`, `msj_drive.py`) and of `qos_set.py` at the freeze is recorded with the results; any
   later change of one of them is a deviation (m11).""")
rep("""   - Scripts `scripts/msj_common.py`, `scripts/msj_controls.py` and `scripts/msj_run.py`.""",
    """   - Scripts `scripts/msj_common.py`, `scripts/msj_controls.py`, `scripts/msj_run.py` and the real-run driver
     `scripts/msj_drive.py` (sec. 6; referee r3's m3).""")
rep("""   - Checkpoints `results/msj_census_<cell>_<part>_runN_checkpoint.jsonl`: append-only, a header line and one line per
     finished census point.""",
    """   - Checkpoints `results/msj_census_<cell>_<part>_runN_checkpoint.jsonl`: append-only, a header line and one line per
     finished census point.
   - The driver's files `results/msj_drive_runN_log.txt` (every launch and exit), `msj_drive_runN_events.jsonl`,
     `msj_drive_runN.json` (its summary) and `msj_drive_runN_<job>_console.txt` (each job's console output), never
     overwritten.""")
rep("""     cell_info, path_of, bstar_pass, bstar_fail, census_order, census_queue, census_label, joint_label, q1_map,
     q2_truncation, q4_phid, q4_census, q6_cells, ladder_coverage, schedule; Q7: strain_roots, q7_kill, q7_window,
     q7_closest); annotate_roots (R11's log on item 2's and the census's root summaries); the rule variant RV-c-light;
     compare_curves; the anchor's continuation (I-17: target_path, kappa_path, _start_fit, _secant_step,
     anchor_continuation; sec. 1.1).""",
    """     cell_info, census_cell_info, path_of, bstar_pass, bstar_fail, census_order, census_queue, census_label,
     joint_label, q1_map, q2_truncation, q4_phid, q4_census, q6_cells, ladder_coverage, schedule, plan_jobs; Q7:
     strain_roots, q7_kill, q7_window, q7_closest); annotate_roots (R11's log on item 2's and the census's root
     summaries); the rule variant RV-c-light; compare_curves; the anchor's continuation (I-17: target_path, kappa_path,
     _start_fit, _secant_step, anchor_continuation; sec. 1.1); the real-run driver `msj_drive.py` (sec. 6).""")
rep("""     in a map curve gives that cell no outcome (Q1 lists it); with no map target, any such failure makes the label
     INCONCLUSIVE. A code failure in a census makes that census declaration INCONCLUSIVE (M-Sigma's rules). A code
     failure in a stage-2 curve gives it no outcome (printed); it changes no label.
   - A job the schedule does not call for is refused by a pre-check before its log is opened, so its run number stays
     free (m3); the strict check after start-up repeats it.
   - A job that crashes is rerun with a new run number N' (after `msj_controls.py --run N'`), or, for a census part,
     resumed from its checkpoint (`--resume R`, a recorded deviation). The schedule and collect read the latest record
     of each job (checked for the prefix, the mode, the k grid, the switches and the declaration) and print its run
     number. A collect run made before every job had finished (verdict INCOMPLETE) is repeated with a new run number.""",
    """     in a map curve gives that cell no outcome (Q1 lists it); with no map target, any such failure makes the label
     INCONCLUSIVE unless the census of every map cell finds a target elsewhere (sec. 1.3; referee r3's m2). A code
     failure in a census makes that census declaration INCONCLUSIVE (M-Sigma's rules) and voids the cell's outcome,
     whatever the census found at its other points -- as a code failure does for a curve (referee r3's m1;
     msj_common.census_cell_info). A code failure in a stage-2 curve gives it no outcome (printed); it changes no label.
   - A job the schedule does not call for is refused by a pre-check before its log is opened, so its run number stays
     free (m3); the strict check after start-up repeats it.
   - A job that crashes is not retried under its run number: its log is kept. It is rerun with a new run number N'
     (after `msj_controls.py --run N'`): `msj_drive.py --run N' --resume N` launches only the jobs whose records are
     missing, a census part with a checkpoint of run N taking over its finished points (`--resume N`); each such launch
     is a recorded deviation. The schedule and collect read the latest record of each job (checked for the prefix, the
     mode, the k grid, the switches and the declaration) and print its run number; collect records job records from more
     than one run number as a deviation. A collect run made before every job had finished (verdict INCOMPLETE) is
     repeated with a new run number.
   - **In a real run no log, record, checkpoint or driver file is moved, renamed or deleted, least of all to reuse its
     run number** (referee r3's m5): a broken job is rerun under a new run number, after a controls run of that number.
     (Between dry runs the builder moved superseded latest records aside; build report secs. 11-13.)""")
rep("""   - M-Sigma's own switches (MSIG_*) must be unset (they change msig_common at import); every script refuses them.""",
    """   - M-Sigma's own switches (MSIG_*) must be unset (they change msig_common at import); every script refuses them.
   - `msj_drive.py` refuses every development switch unless it is given `--dry`; with `--dry` it needs MSJ_DRY=1 and
     MSJ_NO_SIGMA=1 and refuses MSJ_THETA0_SIGMA (sec. 6).""")
# ---- sec. 0.3: the accepted reading and estimate ------------------------------------------------------------------------
rep("""u3^dag m_X u3^*, Test BAU's convention m = U Sigma U^T, in which a_I + a_II = m3 [BUILDER'S READING, for T_u3's
    record only].)""",
    """u3^dag m_X u3^*, Test BAU's convention m = U Sigma U^T, in which a_I + a_II = m3 [ACCEPTED READING, for T_u3's
    record only].)""")
rep("""    below m_R and the heavy states' loops above it are not modelled. [BUILDER'S ESTIMATE]""",
    """    below m_R and the heavy states' loops above it are not modelled. [ACCEPTED ESTIMATE]""")
# ---- sec. 0.5 ----------------------------------------------------------------------------------------------------------
rep("""    at s_min (and 2-3x on the ladder) and that Vu3 would block the verdict for 1-2 days.""",
    """    at s_min (and 2-3x on the ladder) and that Vu3 would block the verdict for 1-2 days.
  - **Round 3** (the author's decisions of 6 October 2026 on referee r3, whose verdict was READY): a census code failure
    voids its cell's outcome (m1); the INCONCLUSIVE path runs the census of every map cell (m2); the real-run driver
    `msj_drive.py` replaces the builder's dry-run queue driver drv6.sh, which exported the development switches and
    could wait forever on a job refused before its log opened (m3); the I-17 texts in msj_common corrected (m4); no log
    or record is moved to reuse a run number (m5); a pass via the census carries the FAIL path's stage 2 (m6); T_u3's
    record convention and C-thr's estimate accepted. None of these was prompted by a result: dry run 21's census found
    no code failure, and no run had taken the INCONCLUSIVE path.""")
rep("""  10. The dry runs of this protocol's code (MSJ_NO_SIGMA=1; MSJ_GRID=18.50 plus the anchor up to run 14): controls runs
      8-15 and 18-21 (K1-K14 all pass, K7b and K12 skipped; run numbers 16 and 17 were never used); dry run 8""",
    """  10. The dry runs of this protocol's code (MSJ_NO_SIGMA=1; MSJ_GRID=18.50 plus the anchor up to run 14): controls runs
      8-15 and 18-26 (K1-K14 all pass, K7b and K12 skipped; run numbers 16 and 17 were never used); dry run 8""")
rep("""      plan, stage 2 and the census of every map cell in one queue on twelve processes, plan, collect. [Numbers: see
      above.]""",
    """      plan, stage 2 and the census of every map cell in one queue on twelve processes, plan, collect. [Numbers: see
      above.] On this protocol's final code (v6): controls run 22; the driver's refusal tests
      (`dry/msj_drive_negative_tests_output.txt`; run number 9002 taken by the last case, which stops at its missing
      controls record) and the driver's dry runs 23-26:
""" + INV)
rep("""  13. Referee scratch of later rounds, if any [to be added].""",
    """  13. The referee's scratch of round 3 (`notes/test_mj_2026-10-01/referee_scratch/ref3_tm3.py` and its output): T_M3 and
      the ladder's T_M3 re-derived at 40 digits with Test BAU's Card, point and reconstruct_mp (agreeing with the
      declared values to 0-1.3e-16); malformed job names run against msj_run.py with MSJ_DRY=1 and MSJ_NO_SIGMA=1, each
      refused at argument validation before any log. No fit, no Q solve, no engine call, no Sigma.""")
# ---- sec. 1.3 ----------------------------------------------------------------------------------------------------------
rep("""- **The path**, after stage 1: PASS if at least one map curve has a target; FAIL if none has and no map curve has a
  code failure; INCONCLUSIVE otherwise (no census; stage 2 of the FAIL path runs for the record). [ACCEPTED READING for
  the INCONCLUSIVE path]""",
    """- **The path**, after stage 1: PASS if at least one map curve has a target; FAIL if none has and no map curve has a
  code failure; INCONCLUSIVE otherwise -- which runs the FAIL path's stage 2 and, like the FAIL path, the census of
  every map cell (referee r3's m2): a census target there gives JOINT-PASS (conditional), otherwise INCONCLUSIVE stands.""")
rep("""- **Stage 1b** (FAIL path only; the author's choice on referee r2's C1): the census of EVERY map cell, in its three
  parts -- 36 jobs, queued with stage 2 on at most twelve processes: stage 2's seven curves first, then the census parts
  in queue order -- the cells by their curve miss ascending (a cell without a consistent root last; ties by list order),
  each cell's p1, p2, p3 in turn -- so that a census target, if one exists, is likely found early. Every part runs to
  completion; nothing stops on a target. (schedule() returns census_cells and census_queue; plan prints them.)""",
    """- **Stage 1b** (FAIL and INCONCLUSIVE paths; the author's choices on referee r2's C1 and r3's m2): the census of EVERY
  map cell, in its three parts -- 36 jobs, queued with stage 2 on at most twelve processes: stage 2's seven curves
  first, then the census parts in queue order -- the cells by their curve miss ascending (a cell without a consistent
  root last; ties by list order), each cell's p1, p2, p3 in turn -- so that a census target, if one exists, is likely
  found early. Every part runs to completion; nothing stops on a target. (schedule() returns census_cells and
  census_queue; plan prints them and the jobs the schedule calls for, in launch order -- state['jobs'],
  msj_common.plan_jobs --, the only jobs the driver launches after stage 1.)""")
rep("""- **Stage 2** (after stage 1; the PASS path eight processes, the FAIL path seven): G0, and at B* V050, VM3, Vmix and
  VMPP-light; then on the PASS path the pass ladder at B*, each rung with its own T_33 by the same definition (K14),
  its T_M3 recorded (record only; K14):""",
    """- **Stage 2** (after stage 1; the PASS path eight processes, the FAIL and INCONCLUSIVE paths seven): G0, and at B*
  V050, VM3, Vmix and VMPP-light; then on the PASS path the pass ladder at B*, each rung with its own T_33 by the same
  definition (K14), its T_M3 recorded (record only; K14):""")
rep("""  (3,3) reading; and on the FAIL path G1 and G2 at B* with the interpolated target.""",
    """  (3,3) reading; and on the FAIL and INCONCLUSIVE paths G1 and G2 at B* with the interpolated target.""")
rep("""- **The code enforces the schedule** (computed from the latest records): a stage-2 curve before stage 1 is complete or
  off its path, a census part before stage 1 is complete, off the FAIL path or at a cell that is not a map cell are refused
  (before the log is opened, and again after start-up); the curves at B* take B* from the schedule, and records declared
  at another B* are not used.""",
    """- **The code enforces the schedule** (computed from the latest records): a stage-2 curve before stage 1 is complete or
  off its path, a census part before stage 1 is complete, off the FAIL and INCONCLUSIVE paths or at a cell that is not a
  map cell are refused (before the log is opened, and again after start-up); the curves at B* take B* from the
  schedule, and records declared at another B* are not used.""")
# ---- sec. 1.5 ----------------------------------------------------------------------------------------------------------
rep("""### 1.5 The census (stage 1b, FAIL path) of every map cell, in three parts""",
    """### 1.5 The census (stage 1b; FAIL and INCONCLUSIVE paths) of every map cell, in three parts""")
rep("""census point counts as unexplored. Checkpoints; a resume (`--resume R`) is a recorded deviation.""",
    """census point counts as unexplored. Checkpoints; a resume (`--resume R`) is a recorded deviation. A code failure at
any census point voids the cell's outcome (rule 0.2.6; referee r3's m1).""")
# ---- sec. 2, K9 --------------------------------------------------------------------------------------------------------
rep("""  ladder's coverage and counts; the schedule on both paths (and forced), the FAIL path with the census of every cell; m8
  (a target from a consistent item-2 root only, no census: TARGET (census), JOINT-PASS (conditional)); RV-c-light on
  synthetic light flags; the strict-pass counts.""",
    """  ladder's coverage and counts; the schedule on all three paths (and forced), the FAIL and INCONCLUSIVE paths with the
  census of every cell; m8 (a target from a consistent item-2 root only, no census: TARGET (census), JOINT-PASS
  (conditional)); RV-c-light on synthetic light flags; the strict-pass counts; referee r3's m1 (a census code failure
  beside a census root in W_exp voids the cell's outcome: INCONCLUSIVE; without the failure the census target stands),
  m2 (the INCONCLUSIVE path: a census target gives JOINT-PASS (conditional; census: F6), none leaves INCONCLUSIVE) and
  m3 (plan_jobs: the missing map curves before stage 1 is complete; then the missing stage-2 curves and the missing
  census parts in queue order).""")
# ---- sec. 3 ------------------------------------------------------------------------------------------------------------
rep("""| no map curve has a target, and a map curve has a code failure | **INCONCLUSIVE** |""",
    """| no map curve has a target, and a map curve has a code failure: the census of EVERY map cell (referee r3's m2) | any census target -> **JOINT-PASS (conditional)** (census: <cells>); otherwise **INCONCLUSIVE** |""")
rep("""- A JOINT-FAIL requires every map cell's census to certify NO TARGET (robust or marginal, under M-Sigma's member rules):""",
    """- A code failure in a cell's curve or in any of its census points voids that cell's outcome: it counts as a code
  failure, whatever its census found at other points (rule 0.2.6; referee r3's m1).
- A JOINT-FAIL requires every map cell's census to certify NO TARGET (robust or marginal, under M-Sigma's member rules):""")
rep("""  censused cell (FAIL path), (ii) B*'s window fits -- the consistent curve fits inside W_exp -- or, without any, its closest""",
    """  censused cell (FAIL and INCONCLUSIVE paths), (ii) B*'s window fits -- the consistent curve fits inside W_exp -- or,
  without any, its closest""")
rep("""  cell's census label (FAIL path), the targets with their sources (curve or census), the qualifiers Q1-Q7.""",
    """  cell's census label (FAIL and INCONCLUSIVE paths), the targets with their sources (curve or census), the qualifiers
  Q1-Q7.""")
rep("""  below it (an extrapolation). FAIL path: G1 and G2 at B* with their targets.""",
    """  below it (an extrapolation). FAIL and INCONCLUSIVE paths: G1 and G2 at B* with their targets.""")
rep("""  curves are declared at the schedule's B*. In a real run a missing record or a mismatch makes the verdict INCOMPLETE.""",
    """  curves are declared at the schedule's B*. In a real run a missing record or a mismatch makes the verdict INCOMPLETE.
  Records from more than one run number (jobs rerun or resumed under a new run number) are a recorded deviation.""")
# ---- sec. 5 ------------------------------------------------------------------------------------------------------------
rep("""  mass. A pass via the census (no curve target) is the weakest form. B* (PASS) is the widest-window cell, the most
  favourable one: a variant with a target there (Q3) says less than one without (referee r2's m4).""",
    """  mass. A pass via the census (no curve target) is the weakest form, and it carries the FAIL (or INCONCLUSIVE) path's
  stage 2 -- G0, the variants at the smallest-miss cell B*, G1 and G2 --, not the ladder: the pass's own ladder is not
  computed (referee r3's m6). B* (PASS) is the widest-window cell, the most favourable one: a variant with a target
  there (Q3) says less than one without (referee r2's m4).""")
rep("""- **INCONCLUSIVE.** This engine does not decide; the reason (a control, a code failure, unexplored points, the theta = 0
  baseline of M2) is recorded.""",
    """- **INCONCLUSIVE.** This engine does not decide; the reason (a control, a code failure, unexplored points, the theta = 0
  baseline of M2) is recorded. A code failure in a map curve leaves INCONCLUSIVE only when the census of every map cell
  finds no target elsewhere (referee r3's m2); a code failure in a census voids its cell (m1).""")
# ---- sec. 6 ------------------------------------------------------------------------------------------------------------
rep("""- **Driver order** (every job with the same `--run N`; a job the schedule does not call for is refused before its log is
  opened; launch what `plan` lists):""",
    """- **The order** (the author): `python msj_controls.py --run N` first, then `python msj_drive.py --run N` -- the real-run
  driver (referee r3's m3; its sha256 recorded at the freeze), which runs steps 2-5 below with step 0 at every launch
  and starts nothing unless the controls record of run N shows every control passing (`--wait-controls` lets it be
  started first: it waits for that record). Every job runs with the same `--run N`; a job the schedule does not call
  for is refused before its log is opened; after stage 1 the driver launches only what a plan lists:""")
rep("""  3. After the twelve: `python msj_run.py plan --run N` (plan1) prints the path, B*, the stage-2 curves and (FAIL path)
     the census queue (census_queue: every map cell's three parts, the closest cells first).
  4. **Stage 2** and, on the FAIL path, **stage 1b** as one queue on at most twelve processes: PASS path `curve G0`,
     `curve V050`, `curve VM3`, `curve Vmix`, `curve VMPP-light`, `curve L1`, `curve L2`, `curve L3` (eight processes);
     FAIL path `curve G0`, `curve V050`, `curve VM3`, `curve Vmix`, `curve VMPP-light`, `curve G1`, `curve G2` first, then
     `census <cell> p1|p2|p3` for the 36 parts in census_queue's order, a new job started whenever a process finishes
     (`notes/test_mj_2026-10-01/scratchpad_copies/drv6.sh` is the builder's queue driver, which applies step 0 at each
     launch).
  5. When every job has finished: `python msj_run.py collect --run N` (once) -> msj_collect.json: the label, the
     qualifiers and the verdict line.""",
    """  3. After the twelve: `python msj_run.py plan --run N` (plan1) prints the path, B*, the stage-2 curves, (FAIL and
     INCONCLUSIVE paths) the census queue (census_queue: every map cell's three parts, the closest cells first) and the
     jobs the schedule calls for (state['jobs']).
  4. **Stage 2** and, on the FAIL and INCONCLUSIVE paths, **stage 1b** as one queue on at most twelve processes: PASS
     path `curve G0`, `curve V050`, `curve VM3`, `curve Vmix`, `curve VMPP-light`, `curve L1`, `curve L2`, `curve L3`
     (eight processes); FAIL and INCONCLUSIVE paths `curve G0`, `curve V050`, `curve VM3`, `curve Vmix`,
     `curve VMPP-light`, `curve G1`, `curve G2` first, then `census <cell> p1|p2|p3` for the 36 parts in census_queue's
     order -- the jobs of plan1's list --, a new job started whenever a process finishes, every job to completion. Then
     plan2: with no new job listed, the queue is over.
  5. `python msj_run.py collect --run N` (once) -> msj_collect.json: the label, the qualifiers and the verdict line.
- **The driver's rules** (`msj_drive.py`; referee r3's m3):
  - it never reuses a run number: it refuses to start if run N has any log, record, checkpoint or driver file other than
    its controls record, and a fresh run (no `--resume`) also refuses latest records of an earlier run;
  - it refuses to start while another driver of the same output directory is alive (a live pid in that driver's start
    event and no end event): two drivers would overwrite each other's latest records;
  - it judges each job by its exit code and its files: exit 0 with its record, finished; a non-zero exit without a log,
    REFUSED before its log opened -- reported and dropped from the queue, never waited on; otherwise FAILED after
    start-up -- reported, never retried (its log is kept); a job is launched at most once by a driver run;
  - a job whose record exists is never relaunched, whatever code failures it records (rule 0.2.6 decides their effect);
  - `--resume R` with a new run number N continues run R: the plans list only the jobs whose records are missing, a
    census part with a checkpoint of run R takes over its finished points (`--resume R`), each launch is a recorded
    deviation, and the driver refuses to resume while a job launched by run R's driver is still running;
  - it refuses the development switches unless `--dry` is given, and a real run before the freeze;
  - every launch and exit is logged (`msj_drive_runN_log.txt`, `msj_drive_runN_events.jsonl`, the summary
    `msj_drive_runN.json`; each job's console output in `msj_drive_runN_<job>_console.txt`); exit code 0 means every
    job finished and the last plan lists no job, 1 an incomplete run, 2 a refusal to start or a failed plan or collect.
  (The builder's dry-run queue driver `scratchpad_copies/drv6.sh` ran dry runs 18-21; it is not used for the real run.)""")
rep("""- **Budget** (m12; measured in the builder's dry runs, build report secs. 6, 9-12; M-Sigma's real run for scale: its""",
    """- **Budget** (m12; measured in the builder's dry runs, build report secs. 6, 9-13; M-Sigma's real run for scale: its""")
rep("""    about 6.9 CPU-hours per cell without Sigma, 83 CPU-hours for the twelve cells.""",
    """    about 6.9 CPU-hours per cell without Sigma, 83 CPU-hours for the twelve cells.
""" + BUD)

# ---- the remaining FAIL-path-only phrases (referee r3's m2) -------------------------------------------------------------
rep("""  its own T_33); on the FAIL path G1 and G2 (sin^2 = 0.05 and 0.10, target 0.050 + (T_33 - 0.050) s/s_min = 0.043283 and
  0.036567 eV; K9).""",
    """  its own T_33); on the FAIL and INCONCLUSIVE paths G1 and G2 (sin^2 = 0.05 and 0.10, target 0.050 + (T_33 - 0.050)
  s/s_min = 0.043283 and 0.036567 eV; K9).""")
rep("""    census (FAIL path: every map cell) scans the whole range [0.25, 6.0] at every point and is free of this; where no""",
    """    census (FAIL and INCONCLUSIVE paths: every map cell) scans the whole range [0.25, 6.0] at every point and is free
    of this; where no""")
rep("""    kappa_H = 15.8 cells, cold at many points, up to 6-10 h); stage 2 (eight curves on the PASS path, seven on the FAIL
    path) about 2-8 h; on the FAIL path the census of every map cell -- 12 cells x 19 points = 228 census points of
    20-60 min each, about 75-230 CPU-hours, i.e. about 7-20 h of wall time on twelve processes beside stage 2 (referee
    r2's estimate: +10-14 h with the hint). Wall time: PASS path about 8-18 h; FAIL path about 15-30 h; collect a few
    minutes.""",
    """    kappa_H = 15.8 cells, cold at many points, up to 6-10 h); stage 2 (eight curves on the PASS path, seven on the FAIL
    and INCONCLUSIVE paths) about 2-8 h; on the FAIL and INCONCLUSIVE paths the census of every map cell -- 12 cells x
    19 points = 228 census points of 20-60 min each, about 75-230 CPU-hours, i.e. about 7-20 h of wall time on twelve
    processes beside stage 2 (referee r2's estimate: +10-14 h with the hint). Wall time: PASS path about 8-18 h; FAIL
    and INCONCLUSIVE paths about 15-30 h; collect a few minutes. The driver's own cost is negligible (it polls every 10
    s); a --resume run costs the missing jobs only.""")

rep("""     nothing persists): right after each job of steps 1-5 is launched, `python qos_set.py <pid>` (scripts/qos_set.py,
     sha256 979e4dcbc872896e4ff8676d1bc882907ad1ffc956d1393d2e9ee3dcd6c8671e, recorded at the freeze) turns that
     process's power throttling off and sets its priority to below normal, so that it may use the performance cores
     while the user's own work keeps precedence.""",
    """     nothing persists): right after each job of steps 2-5 is launched -- the driver does it; for step 1 the author may
     run it by hand --, `python qos_set.py <pid>` (scripts/qos_set.py, sha256
     979e4dcbc872896e4ff8676d1bc882907ad1ffc956d1393d2e9ee3dcd6c8671e, recorded at the freeze) turns that process's power
     throttling off and sets its priority to below normal, so that it may use the performance cores while the user's own
     work keeps precedence.""")

out = src
for old, new in R:
    n = out.count(old)
    if n != 1:
        sys.exit('replacement not unique (%d): %r' % (n, old[:90]))
    out = out.replace(old, new)
assert out.count(MARK) == 1 and out.rstrip('\n').endswith(MARK)
out = out.rstrip('\n') + '\n'
bad = [i + 1 for i, l in enumerate(out.split('\n')) if any(ord(c) > 127 for c in l)]
assert not bad, bad
assert '[BUILDER' not in out, 'a builder marker is left'
with io.open(os.path.join(N, 'protocol_draft_v6.txt'), 'w', encoding='ascii', newline='\n') as f:
    f.write(out)
left = [t for t in ('[DRIVER TESTS', '[DRIVER TEST TIMINGS') if t in out]
print('v6 written: %d lines, %d replacements, placeholders left: %s' % (out.count('\n'), len(R), left))
