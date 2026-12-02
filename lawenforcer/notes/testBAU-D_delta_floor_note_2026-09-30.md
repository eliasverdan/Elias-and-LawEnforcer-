# Test BAU-D: the lower edge of m_1 as a function of delta under P_F -- frozen protocol (30 September 2026)

*Written at the author's request ("design the 2D delta-m1 scan"), after Test BAU-S
(SR/RESULTS_2026-09-30_testBAU-S_typeII_sign.md). Test BAU-S fixed the sign and size of the type-II term by the
triplet parities P_F and found a lower edge of m_1 at the pinned oscillation angles that does not survive letting delta
and theta_23 float. This protocol maps the lower edge of m_1 across delta. The draft (v1) was reviewed by an independent
referee (NOTES/referee_r1.txt: READY WITH FIXES, three MAJOR findings); v2 implemented every finding
(NOTES/fix_log_r1.txt); v3 implemented round 2 (NOTES/referee_r2.txt: READY WITH FIXES, four MAJOR findings;
NOTES/fix_log_r2.txt); round 3 (NOTES/referee_r3.txt: READY TO FREEZE, seven MINOR items) is implemented in this text,
v4 (NOTES/fix_log_r3.txt). Everything above the marker line is frozen at the freeze; results are appended below it,
verdict first, deviations recorded there. SR = spectral_route_2026-09/, NOTES = SR/notes/test_bau_d_2026-09-30/.*

## 0. Question, status and rules

### 0.1 The question

- Under P_F (Test BAU-S sec. 0.1 and 1.3-1.4) the decisive card T0-P(real) of Test BAU passes in both histories, every
  strict pass has vt > 0, and the size window cuts nothing. The neutrino ranges stay broad:
  - at the pinned angles (delta = 212 deg, s23^2 = 0.47) the lower edge of m_1 is 4.19 meV in H2, bracketed by a
    certified FAIL below 4.0 meV, and 4.83 meV in H1 (4.68 meV in S-sign);
  - V3-S (delta and theta_23 free over their NuFIT 3 sigma ranges) has strict passes at m_1 = 1.50 meV (H1,
    delta = 364 deg) and 2.82-3.74 meV (H2, delta 254-288 deg), and every one of its strict passes with
    delta < 210 deg has m_1 >= 5.1 meV. V3-S has no profile, so none of this is certified.
- **Question.** Under P_F, with theta_23 free over its 3 sigma range, how does the lower edge of m_1 depend on delta?
  For which delta does the certified edge lie above m_1* = 4.249 meV, i.e. Sigma m_nu > 64.2 meV (DIP row D2)?
- **Why it matters, and its limits.**
  - An edge that depends on delta is a correlated prediction: delta from the long-baseline experiments (DUNE,
    Hyper-Kamiokande) and Sigma m_nu from cosmology.
  - The whole grid spans Sigma m_nu = 58.8-67.9 meV, so any gap it can show is at most about 9 meV of Sigma. That is
    below the foreseeable cosmological resolution (sigma(Sigma) ~ 15-20 meV). What could matter observationally is
    where the edge sits relative to an upper bound near 64 meV (DIP row D2), and even that only marginally.
  - An edge that is low at every delta means this sector predicts no neutrino mass scale beyond oscillations.

### 0.2 Not blind

- This protocol was designed after Test BAU-S run 1 was read in full: the profile at the pinned angles (labels and
  lower edges), the S-sign ranges, and the 14 strict passes of V3-S, as (delta in deg, s23^2, m_1 in meV):
  - H1: (190.0, 0.572, 5.63), (364.0, 0.484, 1.50), (124.0, 0.451, 12.7);
  - H2: (184.8, 0.478, 13.1), (259.3, 0.578, 4.70), (279.1, 0.526, 5.45), (204.0, 0.435, 23.0), (254.3, 0.447, 3.74),
    (287.7, 0.504, 3.45), (208.7, 0.489, 5.14), (286.9, 0.575, 2.82), (271.2, 0.572, 3.61), (156.9, 0.528, 7.65),
    (156.7, 0.549, 8.07).
- **Known points.** Test BAU-S run 1 recorded P_F-accepted points (cards S, S-sign with pf_consistent, V3-S, the
  profile) in 25 cells of the grid. Per cell, the number of points and the largest recorded R_hi, in H1 and H2:
  - D_0: M_5 (0; 1, 2.24), M_6 (2, 0.078; 3, 3.51). D_1: M_6 (0; 1, 0.667).
  - D_2 (the pinned angles): M_2 (36, 0.00106; 36, 0.0568), M_3 (37, 0.269; 40, 0.00859), M_4 (76, 85.5; 64, 6.67),
    M_5 (113, 895; 120, 25.6), M_6 (163, 1.78e4; 150, 28.0).
  - D_3: M_5 (0; 1, 0.116), M_6 (2, 32.7; 2, 2.69).
  - D_4: M_2 (0; 1, 17.0), M_3 (2, 1.30; 2, 8.60), M_4 (0; 1, 0.0552), M_5 (3, 3.65; 4, 6.34), M_6 (2, 1210; 0).
  - D_5: M_2 (3, 0.027; 6, 7.30), M_3 (1, 0.932; 3, 7.45), M_5 (3, 87.7; 0), M_6 (2, 19.7; 5, 5.70).
  - D_6: M_1 (2, 0.0257; 5, 0.334), M_2 (1, 0.317; 2, 1.3e-5), M_3 (1, 0.330; 0).
  - D_7: M_1 (3, 27.2; 3, 3.00), M_2 (3, 1.63; 0), M_3 (0; 2, 1.8e-6).
- The delta bins, the m_1 bins, the seeding rule and the certification rules (sec. 1.3-1.4) were chosen after reading
  all of this. Also read: Test BAU's variant V3 (without P_F) and DIP's T0 existence corner (m_min = 0.76 meV at
  delta = 364 deg, for vt = 0).
- **Evaluated before the freeze in the other history.** The controls' dry runs evaluate the seeds and decisive known
  points in both histories (C2). So it was known before the freeze that H2's seeds in D_2 M_5, D_2 M_6, D_4 M_5, D_5 M_2
  (m_1 2.815 meV), D_5 M_3 (3.446 meV) and D_5 M_6, and H2's decisive known points in D_4 M_2 (m_1 2.825 meV) and
  D_4 M_3 (3.735 meV), are strict passes in H1 as well; the other seeds are not strict passes in the other history.
  (H2's decisive known points in D_4 M_5, D_5 M_2, D_5 M_3 and D_5 M_6 are the seeds' own records.) After seeing this,
  v2 evaluated the decisive known points in the run; v3 instead evaluates every known point in the other history (sec.
  1.3), which removes the choice of "decisive" points from the run.
- **Fixed before the run by these facts.** H1 has DESI code C in D_4, D_5 and D_7, and H2 in D_2, D_4 and D_5. H1's
  lowest robust strict pass is at most 1.501 meV and H2's at most 2.815 meV, so DELTA-DEPENDENT/MAJOR needs a certified
  edge of at least 3 meV (k* >= 3) in some column of H1 and of at least 4 meV (k* >= 4) in some column of H2.
- Not computed before the freeze: any search in a cell of the grid, and any T0 evaluation in a cell chart other than the
  evaluations of control C2.
- Pre-freeze runs:
  - dry runs of the controls;
  - synthetic end-to-end runs of bau_delta_run.py (BAU_D_SYNTH=1: V_L Haar-random with numpy default_rng(5),
    D = (2e-3, 1, 60) GeV, tiny sizes), which exercise every code path on a non-T0 texture. They mix the T0 known
    points into the synthetic evidence, so their statuses test code paths, not a coherent texture;
  - the referee's scratch checks (NOTES/referee_scratch/), which evaluated no T0 point in a cell chart.

### 0.3 What is inherited

- Everything above the markers of Test BAU (prefix sha256 08e76264...f13e) and Test BAU-S (prefix sha256
  f64dd030...e647):
  - Test BAU's conventions, inputs, histories, stages, scheme and bracket, the pass rule, HIERARCHICAL, TUNED, the
    labels and the search diagnostics;
  - Test BAU-S's principle P_F with its Lambda_beta band, M_Delta band, allowances, windows and precision fallback
    (sec. 1.3-1.4), the rule of its card S (sign and size), and its profile's start selector (the k best starts by
    each objective, with no per-decade cap).
- The scripts of Test BAU and Test BAU-S, unchanged. The new scripts import bau_sign_common. Inside the worker process
  that runs a job, and only for that job, they set these module-level names of bau_common and restore them afterwards:
  - S_SCAN, ML_MIN, ML_MAX, _diverse_top, fast_eval and exact_eval, as Test BAU-S did (the evaluators are replaced by
    Test BAU-S's wrappers with the rule 'pf');
  - OSC_NO_3S, the delta and s23^2 ranges of Test BAU's free-oscillation chart (variant V3), whose delta range is set
    to the cell's bin. The s23^2 range is left at [0.435, 0.585].
- **Acceptance does not depend on the history.** Existence, the acceptance cap and the P_F rule never read the thermal
  history (Card.point, the fast acceptance mask, exact_from_mhat and Test BAU-S's wrappers; referee r1). A point is
  accepted in H1 iff it is accepted in H2. Control C2 checks this on every seed and decisive known point.

### 0.4 Pins

| item | sha256 |
|---|---|
| Test BAU protocol prefix | 2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63 |
| Test BAU-S protocol prefix | 9fc88b12ac6b9d6c140edfc8e97d7fcb758fc0b6dd6b52351ea39a71229d55e9 |
| SR/scripts/bau_common.py | 06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da |
| SR/scripts/bau_controls.py | ea33a0eaf0dc0d581376a7ebaabbbec90e0251c08901f1418124d5e28e93b66d |
| SR/scripts/bau_run.py | ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621 |
| SR/scripts/bau_sign_common.py | 988ab7575efd0fc81e24f9a4be4bdc47a52e1a045eca213372859d15d5ab2af6 |
| SR/scripts/bau_sign_controls.py | bce0ae904b90dc12a45a566b0b0112778217a0545ad3ee563e9fe9764655788f |
| SR/scripts/bau_sign_run.py | b8fbfe202998167f0f8acd9e10255caf1c19e0cad0f4d3238f98845b177e0353 |
| SR/results/bau_sign_run_run1.json (seeds, known points) | f7aa7064ab284dde56ff42a79890525230159e7379b0c320c1bd22d57f4a3636 |
| SR/results/bau_run_run1.json, SR/results/bau_edge_run_run1.json | as pinned by Test BAU-S (its C0 is run as part of C0 here) |

### 0.5 Rules

1. **Freeze.** As Test BAU rule 1, for this file: the prefix is the raw bytes up to and including the marker line
   (which begins "(Results follow below"); the marker occurs once; every script recomputes the sha256 and aborts on a
   mismatch.
2. **Runtime and logs.** As Test BAU rules 2 and 4 (CPython 3.12.14 with SR/scripts/_deps; ASCII output; one log per
   script and run, never overwritten; JSON records), with file names bau_delta_<name>_runN_output.txt,
   bau_delta_<name>.json and bau_delta_<name>_runN.json. The run's JSON is written compact (sec. 1.6).
3. **Order.** bau_delta_controls.py first. bau_delta_run.py aborts unless the controls JSON of the same run and prefix
   records every control passing and was written by the same bau_delta_common.py (sha256).
4. **Seeds.** Scans use Test BAU's formula S + 100000 card + 10000 variant + 1000 draw + 10 class + history, with card
   0, variant 0, draw = the cell index c = 7 j + k (0-55; sec. 1.1) and history 0 (H1) or 1 (H2). Stage 1 uses
   S_A = 20260930200000 and S_B = 20260930700000; stage 2 uses S_A = 20260930300000 and S_B = 20260930800000. These are
   disjoint from each other and from the seeds of Test BAU, Test BAU-E and Test BAU-S (control C1). Every job checks
   that its scan used exactly these seeds, and fails otherwise. Calibration draws use seed + 7, as in Test BAU. The
   synthetic development texture uses V_L = Haar(numpy default_rng(5)) and D = (2e-3, 1, 60) GeV, as Test BAU-S's did.
5. **BROKEN, INCOMPLETE.** As Test BAU rule 7, with the verdict lines "Test BAU-D: BROKEN" and "Test BAU-D: INCOMPLETE
   (...)". A history without a strict pass at the end (impossible if C2 passes) makes the run BROKEN. Tolerances,
   grids, seeds, sizes and rules never change after the freeze.
6. **Workload.** Fixed by this protocol (stage 2 runs exactly on the cells that sec. 1.4 selects); a slower run is not
   cut.
7. **Development guards.** bau_delta_run.py refuses BAU_D_DRY without BAU_D_SYNTH and BAU_D_SYNTH without BAU_D_DRY.
   A dry run refuses to write into SR/results, and a real run refuses to write anywhere else. In a synthetic run,
   BAU_D_SYNTH_NOREC=1 drops the recorded T0 points, and BAU_D_SYNTH_NOPOINTS=1 skips the cross-history and boundary
   points, so that the searches, stage 2 and the gate are exercised on a coherent synthetic texture.

## 1. Design (frozen)

### 1.1 The grid

- **delta bins** D_j = [124 + 30 j, 154 + 30 j] deg, j = 0..7. They tile NuFIT 6.0's normal-ordering 3 sigma range
  [124, 364] deg, the range of Test BAU's V3, in 30 deg steps. The best fit, 212 deg, lies in D_2.
- **m_1 bins** M_k, k = 0..6: the first seven bins of Test BAU-S's profile, in eV: [1e-7, 1e-3], [1e-3, 2e-3],
  [2e-3, 3e-3], [3e-3, 4e-3], [4e-3, 4.249e-3], [4.249e-3, 5e-3], [5e-3, 6.5e-3].
  - M_0-M_4 lie below m_1* = 4.249 meV, where Sigma m_nu = 64.2 meV at the NuFIT best-fit splittings.
  - m_1 > 6.5 meV is not scanned. Where a delta bin has no strict pass below 6.5 meV, the verdict says so (sec. 2).
- **Cells.** Cell (j, k) has index c = 7 j + k. There are 56 cells, each run in H1 and in H2.

### 1.2 The card of a cell, and the two search stages

- T0-P(real) in normal ordering, all 16 classes, with the P_F rule of Test BAU-S's card S (sign and size): the
  configuration of Test BAU-S's V3-S, restricted to the cell.
  - delta is uniform in D_j, s23^2 uniform in [0.435, 0.585], and m_1 log-uniform in M_k.
  - theta_12, theta_13 and the mass splittings are at the NuFIT best fit (Test BAU sec. 0.4). rho, sigma, rho_L,
    sigma_L and u_vt are as in card S.
  - Polish starts: the k best by each objective, with no per-decade cap.
- **Stage 1** (every cell and history, 112 jobs): Test BAU's variant sizes (15, 16, 4, 16, 2; seeds A and B), with one
  more Sobol step in M_0 (16, 16, 4, 16, 2), because M_0 spans four decades of m_1. The free-oscillation chart doubles
  the Sobol count, to 2^16 (M_0: 2^17) points per class and seed.
- **Stage 2** (the leading candidates of sec. 1.4 only): the same card with independent seeds (rule 4) and one more
  Sobol step: (16, 16, 4, 16, 2), and (17, 16, 4, 16, 2) in M_0.

### 1.3 Points besides the searches

- **Seeds.** For each cell and history: of the strict passes of that history recorded in Test BAU-S run 1 (cards S,
  S-sign, V3-S and the profile; SR/results/bau_sign_run_run1.json) that are P_F-consistent and lie in the cell, the one
  with the lowest m_1. A point on a bin edge belongs to the lower bin. There are 11 seeds:
  - H1: D_2 M_5 (m_1 4.675 meV, S-sign), D_2 M_6 (5.182, S), D_7 M_1 (1.501, V3-S, delta = 364.0 deg);
  - H2: D_2 M_4 (4.187, profile), D_2 M_5 (4.528, profile), D_2 M_6 (5.000, profile), D_4 M_3 (3.614, V3-S),
    D_4 M_5 (4.701, V3-S), D_5 M_2 (2.815, V3-S), D_5 M_3 (3.446, V3-S), D_5 M_6 (5.449, V3-S).
  - Each seed is mapped to its cell's chart (log_m1 and u_delta rescaled to the cell's bins; for points of S, S-sign
    and the profile, u_delta and u_s23 added for delta = 212 deg and s23^2 = 0.47; the other coordinates unchanged).
  - Every stage-1 job evaluates, after its search, the seeds of BOTH histories that lie in its cell, with the frozen
    evaluator wrapped by the P_F rule. A seed of the other history that is a strict pass in this history counts
    here too.
- **Known points.** Every P_F-accepted point recorded in Test BAU-S run 1 (the cards above) that lies in a cell: 907
  points, 72 of them outside D_2 (sec. 0.2). A known point of either history proves that its cell is not empty in both
  histories. A known point of history h brings its recorded R_hi into history h. Phase A2 evaluates every known point
  in the OTHER history (seeds excepted, which phase A already evaluated there).
- **Cross-history points.** In every cell and history h: the other history's points found in that cell and not taken
  from history h (its search points, and the points it evaluated from its own records or its own boundary points): its
  3 lowest-m_1 strict passes, and, where the stage-1 label of history h is FAIL or EMPTY, also its 3 accepted points of
  highest R_hi. They are evaluated in history h with the same chart coordinates (phases B and D).
- **Boundary points.** An accepted point that is a strict pass or reaches R_thr/3 and sits on a clipped edge of its
  cell's chart (log_m1 or u_delta within 1e-9 of 0 or of 1) is, to that accuracy, a point of the neighbouring cell
  across that edge, since bin edges are not physical thresholds. Every such point (any source except boundary points
  themselves) is evaluated in each neighbouring cell across its edges, in each history whose stage-1 label there is FAIL
  or EMPTY, with coordinates clipped to [0, 1 - 1e-12] as the polish clips them. The result counts as a point of that
  neighbour (phases B and D).
- **Phases.** A: stage 1 with the seeds; A2: the known points in the other history; B: cross-history points, then
  boundary points, then the leading candidates (sec. 1.4); C: stage 2; D: cross-history points, then boundary points, of
  everything new. No point is evaluated twice in the same cell and history.
- **The invariant of sec. 0.3, checked in phase A2.** Every known point should be accepted in the other history. In the
  real run, a known point that is not (and has no evaluation error) is evaluated again in its own history, in the same
  cell chart. If it is accepted there, acceptance depends on the history and the run is BROKEN. If it is not, the point
  is reported as not reproduced in the cell chart.
- Seeds, known, cross-history and boundary points never enter the search statistics or search diagnostics. An
  evaluation error is recorded and the point is dropped; the cell's known points still apply.

### 1.4 Certification and the cell status

- **The evidence** of cell (j, k) in history h:
  - its points: the accepted exact points of its stage-1 and stage-2 searches, and its evaluated seeds, known,
    cross-history and boundary points, all in history h;
  - its known points of history h (recorded R_hi);
  - whether the cell is non-empty: an accepted point in it from any search, seed, boundary point or known point, in
    either history.
- **Candidate.** A cell whose stage-1 label is FAIL, or EMPTY in a cell that is not non-empty; whose points include no
  strict pass; in which no point and no known point of history h has R_hi >= R_thr/3; and which passes the known-point
  diagnostic.
  - **Known-point diagnostic** (the analogue of Test BAU's seed agreement): it fails if the best non-search evidence of
    history h in the cell (the recorded R_hi of its known points and the R_hi of its evaluated non-search points) is at
    least R_thr/10 and exceeds 1.5 times the best R_hi of the cell's searches (or the searches have no positive R_hi).
- **Leading candidates.** After phase B, for each history and delta bin, the cells M_0 ... M_{k-1} of the longest
  prefix of candidates. Stage 2 runs on exactly these cells.
- **Final status** of cell (j, k) in history h, after phases A-D:
  - **PASS** if its points include a strict pass;
  - **FAIL (excluded)** if both stage labels are FAIL, the two stages agree (their best R_hi lie within a factor 1.5
    of each other, or both below R_thr/10, as in Test BAU's seed agreement), no point and no known point of history h
    reaches R_thr/3, and the known-point diagnostic passes;
  - **EMPTY (excluded)** if both stage labels are EMPTY and the cell is not non-empty (no accepted point from any
    source, in either history), and the diagnostic passes;
  - otherwise **FINE-TUNED-ONLY** if some point passes but none strictly, and **NOT-CERTIFIED** if none passes. Mixed
    stage labels (FAIL and EMPTY) and EMPTY labels in a non-empty cell are NOT-CERTIFIED ("a stage missed the accepted
    region"). The reason is always recorded.
- **Clamping.** The m_1 of a strict pass is clamped to its cell's bin: p = min over the cell's strict passes of
  max(lo_k, min(m_1, hi_k)). A chart edge gives m_1 one ulp outside the bin (at log_m1 = 0, Card.point returns
  4.248999999999999e-3 in M_5; referee r1), which would otherwise break c <= p.
- **Contradicted stage-1 exclusion:** stage-1 label FAIL or EMPTY, and a point from a source other than the stage-1
  search (stage 2, a seed, a known, cross-history or boundary point) is a strict pass or reaches R_thr/3, or a known
  point of history h reaches R_thr/3, or the known-point diagnostic fails, or (stage-1 label EMPTY) the cell is
  non-empty. **Overturned:** contradicted, or the two stage labels are FAIL and EMPTY in either order, or both are
  FAIL and the stages disagree. **Tested:** a stage-1 exclusion with at least one independent check (stage 2 ran, a
  known point of history h lies in the cell, the label is EMPTY and so is checked by the other history's search, or the
  cell holds an accepted non-search point).

### 1.5 What a cell reports

- The stage labels (with Test BAU's rule variants RV-HIER10, RV-TUNE100, RV-SEQ), the final status and its reason;
  accepted, passing and strict counts; the best strict R_lo; the MARGINAL flag of the final strict passes (the largest
  R_lo below 3 R_thr).
- The lowest strict pass: m_1 (clamped and raw), Sigma m_nu, delta, s23^2, class, vt, z_start of the dominant state,
  R_lo, its source (stage 1 or 2, a seed, or a known, cross-history or boundary point) and the history in which it was
  found, and whether it sits on a chart edge. The lowest robust strict
  pass (R_lo >= 3 R_thr) and the lowest interior strict pass (z_start < 2.9: the dominant state starts below the tail
  edge z_start = 3, where most of Test BAU's strict passes sit).
- The number of vt < 0 strict passes; rule-rejected points; Test BAU-S's P_F counters; the search diagnostics; for
  EMPTY stage labels, the samples that exist, the samples accepted by the cap before P_F, and whether any sample
  survived P_F; the evaluated recorded points and boundary points; the known-point counts.

### 1.6 Outputs

- bau_delta_run.json and bau_delta_run_runN.json (identical), compact JSON. Per job they hold the summary, the report,
  the scan statistics and the exact records restricted to the keys listed in bau_delta_common.KEEP, with a reduced
  P_F record; per cell and history the evidence summary and final status; the seeds and known points; the record of
  every evaluated known (A2), cross-history and boundary point; the reliability figures; the labels. The pass rule,
  HIERARCHICAL, TUNED, the search diagnostics and the floor quantities can be recomputed from these.
- The full exact records are in the per-job checkpoint file bau_delta_run_runN_checkpoint.jsonl.

## 2. Decisive quantities, labels and verdict line

- **Excluded cell:** final status FAIL or EMPTY (sec. 1.4).
- **Column quantities,** for history h and delta bin D_j:
  - p_hj = the lowest clamped m_1 over the strict passes in the column's seven cells (+inf if there is none);
  - k*_hj = the number of leading excluded cells, i.e. the largest k with M_0 ... M_{k-1} all excluded;
  - c_hj = the lower edge of M_{k*} (1e-7 eV if M_0 is not excluded, 6.5e-3 eV if all seven cells are excluded).
  - The lower edge of m_1 at delta in D_j lies in [c_hj, p_hj]; the run asserts c_hj <= p_hj.
- **Floor label** of history h, in this order:
  - NO-FLOOR if every column has a strict pass in M_0 (the edge is below 1 meV at every delta);
  - DELTA-DEPENDENT iff max_j c_hj > min_j p_hj: some m_1 is certified excluded in one delta bin and reached by a
    strict pass in another;
  - DELTA-FLAT iff there is a k >= 1 such that, in every delta bin, M_0 ... M_{k-1} are excluded and M_k holds a strict
    pass;
  - UNDECIDED otherwise.
- **Witnesses and gap.** j_hi = argmax_j c_hj and j_lo = argmin_j p_hj; the gap is Sigma(c_{h,j_hi}) - Sigma(p_{h,j_lo})
  (Sigma from m_1 at the best-fit splittings). The robust gap uses, instead of p, the lowest robust strict pass (R_lo
  >= 3 R_thr) over the grid.
- **Tier** of a DELTA-DEPENDENT history: MAJOR if the robust gap is at least 1 meV of Sigma m_nu, MINOR otherwise.
- **MAJOR pairs** of a history: the pairs of delta bins (a, b) with Sigma(c_{h,a}) - Sigma(p^rob_{h,b}) >= 1 meV,
  where p^rob_{h,b} is the lowest robust strict pass of column b. A DELTA-DEPENDENT history is MAJOR iff it has one.
- **ROBUST** (across histories):
  - DELTA-DEPENDENT and MAJOR in both, with a common MAJOR pair (a, b): the same delta bin a is certified high against
    the same delta bin b in both histories. The common pairs are printed.
  - DELTA-FLAT in both with the same k; or NO-FLOOR in both.
  - UNDECIDED is never ROBUST.
- **DESI code** of (h, j), cell-based, from DIP row D2 (reported only and prior-mixed, as in Test BAU-S):
  - C (compatible) if a cell among M_0-M_4 holds a strict pass;
  - T (tension) if M_0-M_4 are all excluded;
  - U otherwise.
  - The correlated statement lists the delta bins with T in both histories and those with C in both.
- **Global lower edge** of history h over the 3 sigma delta range: [min_j c_hj, min_j p_hj].
- **Reliability gate.** For each history: r = the fraction of its leading candidates (sec. 1.4) that end up overturned,
  and r_last = the fraction of the last cells of its candidate prefixes (the cells that set c) that end up overturned.
  If max(r, r_last) > 0.2, the gate fires: the second search is not reliable enough in this regime, and every exclusion
  of that history is voided in the decisive reading.
- **Readings.** The decisive reading applies the gate to the final statuses; all labels, tiers, ROBUST, DESI codes and
  edges of the verdict are those of the decisive reading. Reported with it: the primary reading (the final statuses,
  without the gate) and the strict reading (every exclusion of a history voided if any of its tested stage-1 exclusions
  is overturned), with the number of tested and overturned stage-1 exclusions.
- If a column gives c > p (impossible after clamping), the run writes "Test BAU-D: BROKEN" with the JSON.
- **Rule variants** (reported only): the labels with Test BAU's RV-HIER10, RV-TUNE100 and RV-SEQ pass rules applied to
  the strict passes, with the exclusions of the decisive reading.
- **Reported with it:** Sigma m_nu at c_hj and p_hj; per column the lowest strict pass with its source and chart-edge
  flag, the lowest robust and lowest interior strict passes; the stage and final label grids; the number of vt < 0
  strict passes over the grid.
- **Verdict line:** "Test BAU-D: floor(delta) [H1 <label>[/<tier>], H2 <label>[/<tier>]]<, ROBUST (common pairs
  D<a>>D<b>, ...)>; witnesses H1 <D<j> edge <c> meV vs D<j> pass <p> meV, gap <g> meV (robust D<j>, <g> meV) | ->, H2
  <...>; global edge H1 [c, p] meV, H2 [c, p] meV; lowest strict pass by delta bin H1 [p_0, ..., p_7] meV, H2 [...];
  certified edge by delta bin H1 [c_0, ..., c_7] meV, H2 [...]; DESI by delta bin H1 <eight codes>, H2 <eight codes>
  (T in both: <bins>; C in both: <bins>); reliability H1 r <n>/<n>, last <n>/<n>, gate <passed|FIRED>, tested <n>,
  overturned <n>; H2 ...; primary reading [H1 <label>, H2 <label>]; strict reading [H1 <label>, H2 <label>]; vt < 0
  strict passes <n>". Witnesses are printed for DELTA-DEPENDENT only. A column without a strict pass below 6.5 meV
  prints ">6.5". If nonzero, "; precision fallback at <n> exact point(s)" and "; evaluation errors at <n> recorded,
  cross-history or boundary point(s)" are appended. The label grids are printed with it.

## 3. Controls (all must pass before bau_delta_run.py runs)

- **C0 pins.** This file's prefix and marker; Test BAU-S's C0 (its prefix, Test BAU's prefix, the three Test BAU
  scripts, the two Test BAU JSON records and Test BAU's K0 checks); the three Test BAU-S scripts; the Test BAU-S run-1
  JSON record.
- **C1 plumbing,** inside worker processes, for the cells (0, 0), (2, 4) and (7, 6), in H1 and H2 and both stages:
  - the card's delta at u_delta = 0, 1/2, 1 equals the bin's lower edge, midpoint and upper edge (1e-12 relative, in
    degrees); s23^2 at u_s23 = 0 and 1 equals 0.435 and 0.585; m_1 at log_m1 = 0, 1/2, 1 equals lo, sqrt(lo hi), hi;
  - the scan's decade bookkeeping uses the m_1 bin; the card has 16 classes; log_m1 and u_delta sit at the chart
    indices the boundary rule uses;
  - the worker is in the restored state when the probe starts; during the probe every override is in place (S_SCAN of
    the stage, ML_MIN, ML_MAX, _diverse_top, fast_eval, exact_eval, the rule, OSC_NO_3S); the same worker is restored
    afterwards;
  - the seed map: the 7168 scan seeds of both stages (2 stages x 56 cells x 2 histories x 16 classes x 2 seeds) are
    distinct and disjoint from the scan seeds of Test BAU, Test BAU-E and Test BAU-S; the stage sizes are as in sec.
    1.2.
- **C2 seeds and decisive known points,** each evaluated in its cell's chart in both histories with the run's point
  evaluator:
  - the 11 seeds, in their own history: m_1, delta and s23^2 to 1e-12 relative (delta in degrees); R_lo, R_hi,
    R_core_lo and R_c to 1e-9 relative; the strict flag, the P_F verdict, and c_eff(Lambda) to 1e-9 relative; the
    cell as listed in sec. 1.3;
  - the decisive known points (for each cell and history with known points, the one with the largest recorded R_hi), in
    their own history: accepted, and R_hi to 1e-9 relative; the cell;
  - every seed and decisive known point in the other history: accepted (sec. 0.3). How many seeds and how many decisive
    known points are strict passes in the other history is recorded;
  - no evaluation error.
- **C3 certification and floor logic.** The functions that compute the cell status, the contradicted flag, the column
  quantities, the labels, the witnesses and tiers, ROBUST and the DESI codes are checked on hand-built cases with
  literal expected values, and the labels and DESI codes also against an independent re-implementation of sec. 2. The
  cases cover:
  - statuses: a strict search pass; FAIL and EMPTY confirmed; EMPTY with accepted points elsewhere; stage 2 not run;
    a known point reaching R_thr/3; the known-point diagnostic failing and passing; a strict seed in an EMPTY cell; a
    pass one ulp below its bin (clamped); a passing but not strict point; a stage-2 point reaching R_thr/3; a boundary
    point reaching R_thr/3; both stages EMPTY with a low recorded point; stage-1 EMPTY in a non-empty cell then stage-2
    FAIL; stage-1 FAIL then stage-2 EMPTY; the diagnostic fired by a non-search point (all NOT-CERTIFIED); two FAIL
    stages that agree (FAIL) and that disagree (NOT-CERTIFIED);
  - grids: FLAT at k = 3; NO-FLOOR; DEPENDENT; UNDECIDED; the one-ulp boundary (FLAT at k = 5, DESI T); a tie c = p;
    a fully excluded column; DESI U;
  - aggregation: a MAJOR tier and its gap; ROBUST with a common pair; MINOR without a robust low pass; not ROBUST with
    opposite witnesses; not ROBUST when UNDECIDED; referee r2's counterexample (MAJOR in both, opposite directions: not
    ROBUST); FLAT with different k (not ROBUST); NO-FLOOR in both (ROBUST); a robust witness column that differs from
    the p witness column;
  - candidacy, overturned (including disagreeing stages) and tested (an errored point is no check) on fake evidence;
  - the phase helpers on fake evidence: the leading candidates (a contradicted EMPTY is not a candidate), the boundary
    tasks (an edge pass of one history reaches the neighbour in both histories, once), the cross-history tasks (strict
    and top-R_hi points, none taken from the target history) and the reliability gate.

## 4. Expectations (priors, written before any search in a cell)

- Every strict pass of the grid has vt > 0: 97 %.
- Floor label in each history: DELTA-DEPENDENT 50 % (MAJOR 35 %, MINOR 15 %), DELTA-FLAT 5 %, NO-FLOOR 10 %,
  UNDECIDED 35 %. ROBUST: 20 %.
  - Reason: the seeds already give passes at m_1 = 1.5 meV (H1, D_7) and 2.8 meV (H2, D_5). At the pinned angles Test
    BAU-S excluded m_1 < 3 meV (H1) and m_1 < 4 meV (H2); if D_2 keeps part of that exclusion with theta_23 free and
    survives stage 2, the label is DELTA-DEPENDENT. Many cells may come out NOT-CERTIFIED (THEORY-LIMITED stage labels
    are common near a floor), which pushes towards UNDECIDED.
- At least one delta bin with T in both histories: 20 % (the candidates are D_0 and D_1, where V3-S found strict passes
  only above 7 meV).
- At least one overturned tested stage-1 exclusion in some history (the strict reading differs): 60 %.
- The reliability gate fires in at least one history: 35 %.

## 5. What the outcomes mean

- **DELTA-DEPENDENT/MAJOR in a history:** T0 with P_F makes a correlated (delta, Sigma m_nu) statement in that history.
  In delta bins with a certified edge c_hj, Sigma m_nu >= Sigma(c_hj). If a future measurement put delta in such a bin
  and a cosmological bound fell below Sigma(c_hj), the construction would be under tension (with D2's caveats). The
  gap is at most about 9 meV of Sigma, below foreseeable cosmological resolution, so this is a structural feature
  rather than a near-term test, except where the T/C pattern straddles an upper bound near 64 meV. ROBUST means the
  statement does not depend on the declared thermal history.
- **DELTA-DEPENDENT/MINOR:** the edge depends on delta by less than 1 meV of Sigma (or only through marginal passes); no
  usable correlated statement.
- **T in both histories for some delta bins:** for delta in those bins the construction needs Sigma m_nu > 64.2 meV.
  That is a tension with D2 if delta lands there, not a falsification, since D2 is prior-mixed.
- **DELTA-FLAT:** the edge does not depend on delta at 30 deg resolution; the common certified edge is a statement for
  every delta in the 3 sigma range.
- **NO-FLOOR:** strict passes below 1 meV at every delta; T0 with P_F predicts no neutrino mass scale beyond
  oscillations.
- **UNDECIDED:** too few cells can be certified; no correlated statement.
- **Gate fired:** in that history more than a fifth of the leading candidates, or of the prefix ends, were
  overturned; its exclusions are void and the history is read from its strict passes only. r_last is deliberately
  conservative: it also counts a stage 2 that merely moves an edge down by one cell, and with few prefixes one overturn
  fires it (1 of 4 gives 0.25). A fired gate means that the edges are not stable under a second search, not that the
  exclusions are shown false.
- **Strict reading different from the decisive one:** some stage-1 exclusions were overturned, but few enough that
  the gate did not fire; the decisive reading stands on exclusions confirmed by two independent searches and by every
  available control, and is only as good as those checks.
- **Scope:**
  - T0 with S_u = +1, P_F, the two declared histories, normal ordering, delta and theta_23 within 3 sigma, and theta_12,
    theta_13 and the splittings at their best fit;
  - an exclusion means no pass within Test BAU's frozen vt chart (|vt| <= 5e-10 GeV, and the existence bound for
    vt > 0), not within the whole P_F window, which reaches above 5e-10 GeV at most recorded points (referee r1: at
    1768 of 2165; no recorded strict pass sits at that ceiling);
  - exclusions are search-based: FAIL and EMPTY mean that two independent searches of the declared size, and every
    available control, found no point reaching R_thr/3 or no accepted point.

## 6. Scripts, outputs, budget

- SR/scripts/bau_delta_common.py: pins, start-up and guards, the grid, the cell overrides, the jobs, the seeds and the
  known, cross-history and boundary points, the certification rules, the phase helpers, the reliability gate, the floor
  and DESI logic, the compact record.
- SR/scripts/bau_delta_controls.py: C0-C3 -> SR/results/bau_delta_controls_runN_output.txt, bau_delta_controls.json.
- SR/scripts/bau_delta_run.py: phases A, A2, B, C and D -> SR/results/bau_delta_run_runN_output.txt, bau_delta_run.json,
  the per-job checkpoint.
- A pool of 8 worker processes, the larger m_1 bins first. The kappa tables are built once, in the pool.
- Budget (estimates, not rules): controls about 5 min; stage 1 about 2.5-3.5 h wall; phase A2 (about 900 known
  points) about 10-15 min; cross-history and boundary points a few minutes each; stage 2 about 0.5-1 h. For
  comparison, Test BAU-S's V3-S jobs took 800-1030 s, its FAIL bins 210-280 s and its EMPTY bins 25 s; the synthetic
  dry run took 5-7 s per exact point.

(Results follow below; nothing above this line was edited after the run.)

## Closure (7 October 2026): not run

- **The main run was never started.** Controls run 1 passed (ALL PASS;
  `results/bau_delta_controls_run1_output.txt`), but `scripts/bau_delta_run.py` was not launched.
- **Why it was closed.** On 7 October 2026 the authors reviewed the programme and closed the line of
  phenomenological completion tests (`START_HERE.md`, "Since 27 September").
  - This test sets a declared texture against declared inputs.
  - Its outcome would bear on generic left-right-symmetric Pati-Salam models, not on the metric bundle.
- **No label is assigned.**
- **The frozen record is intact.** Nothing above the marker was changed, and the frozen prefix
  (sha256 bd5764e3...f4d482, frozen 30 Sep 14:47:05) still verifies.

## Run 1 after reopening (8 October 2026)

*Reopened at the user's request on 8 October 2026 ("commit the note and run BAU-D"), the day after the closure above;
the closure section is left as written.*
- *Nothing above the marker changed.* The run's C0 recomputed the prefix sha256 bd5764e3...f4d482 (MATCH).
- *The three scripts match NOTES/freeze_record.txt.*
- *K0 re-verified the runtime:* CPython 3.12.14, numpy 2.5.3, scipy 1.18.1, mpmath 1.3.0, single-threaded BLAS.
- *The run used controls run 1 (30 Sep), as rule 3 allows:* same run number, prefix and bau_delta_common.py.

### Verdict under the frozen rules

**H2: DELTA-DEPENDENT/MAJOR. H1: UNDECIDED, because its reliability gate fired. Not ROBUST.**
- **The edge in H2.** The certified lower edge of m_1 depends on delta:
  - for delta in 124-244 deg it is 3-4.25 meV;
  - for delta in 244-364 deg it is at most 1 meV, and strict passes reach 1.33-2.69 meV.
- **The gap.** The robust gap is 3.97 meV of Sigma m_nu (64.2 against 60.2 meV; witnesses D_1 and D_7).
- **DESI.** The code is T only in H2's D_1 (delta 154-184 deg); no delta bin has T in both histories.
- **vt.** Every strict pass of the grid has vt > 0.

The verdict line as printed (log, verbatim):

```
Test BAU-D: floor(delta) [H1 UNDECIDED, H2 DELTA-DEPENDENT/MAJOR]; witnesses H1 -, H2 D1 edge 4.25 meV vs D7 pass 1.33 meV, gap 3.97 meV (robust D7, 3.97 meV); global edge H1 [0.0001, 1.33] meV, H2 [0.0001, 1.33] meV; lowest strict pass by delta bin H1 [3.69, 4.62, 4.09, 3.77, 2.69, 1.9, 1.39, 1.33] meV, H2 [3.69, 4.62, 4.09, 3.77, 2.69, 1.9, 1.67, 1.33] meV; certified edge by delta bin H1 [0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001] meV, H2 [3, 4.25, 4, 3, 1, 1, 0.0001, 0.0001] meV; DESI by delta bin H1 CUCCCCCC, H2 CTCCCCCC (T in both: none; C in both: D0,D2,D3,D4,D5,D6,D7); reliability H1 r 3/17, last 3/7, gate FIRED, tested 17, overturned 3; H2 r 1/18, last 1/6, gate passed, tested 19, overturned 2; primary reading [H1 DELTA-DEPENDENT, H2 DELTA-DEPENDENT]; strict reading [H1 UNDECIDED, H2 UNDECIDED]; vt < 0 strict passes 0
```

**The run.** bau_delta_run.py run 1, 2026-10-08 12:33:47-17:32:37 (17929 s; pool of 8; kappa tables 264 s).

| phase | work | time |
|---|---|---|
| A | 112 stage-1 jobs | wall 15268 s |
| A2 | 896 known points, in the other history | 573 s |
| B | 225 cross-history points; no boundary point to evaluate | 81 s |
| C | 35 stage-2 jobs, on the leading candidates (H1 17, H2 18) | wall 1720 s |
| D | 26 cross-history points and 1 boundary point | 12 s |

**Integrity.**
- No job failed.
- No evaluation error at any recorded, cross-history or boundary point.
- No precision fallback.
- The invariant of sec. 0.3, checked in phase A2, holds. All 896 known points are accepted in the other history, with 0
  not accepted and 0 evaluation errors; 51 of them are strict passes there.

**Outputs.**
- results/bau_delta_run_run1_output.txt;
- bau_delta_run.json and bau_delta_run_run1.json, identical, 19.5 MB each;
- the per-job checkpoint bau_delta_run_run1_checkpoint.jsonl, 32.8 MB, left untracked as for Tests BAU and BAU-S.

**Deviations.** None from the frozen design or rules. The reopening departs from the closure decision of 7 Oct and is
recorded here; it changed nothing that the protocol fixes.

### The edge by delta bin (decisive reading)

| delta bin (deg) | H2 certified edge c (Sigma) | H2 lowest strict pass p (Sigma) | H2 lowest interior pass | H1 lowest strict pass | DESI H1/H2 |
|---|---|---|---|---|---|
| D_0 124-154 | 3.00 meV (62.4 meV) | 3.69 meV (63.4 meV), at delta 124.0 deg, the 3 sigma edge | 4.05 meV | 3.69 meV | C/C |
| D_1 154-184 | 4.25 (64.2) | 4.62 (64.8) | 4.64 | 4.62 | U/T |
| D_2 184-214 (best fit 212) | 4.00 (63.8) | 4.09 (64.0) | 4.44 | 4.09 | C/C |
| D_3 214-244 | 3.00 (62.4) | 3.77 (63.5) | 3.79 | 3.77 | C/C |
| D_4 244-274 | 1.00 (59.9) | 2.69 (62.0) | 3.00 | 2.69 | C/C |
| D_5 274-304 | 1.00 (59.9) | 1.90 (60.9) | 2.92 | 1.90 | C/C |
| D_6 304-334 | none (58.8) | 1.67 (60.6) | 1.70 | 1.39 | C/C |
| D_7 334-364 | none (58.8) | 1.33 (60.2) | 1.68 | 1.33 | C/C |

- **"none"** means M_0 is not excluded (c = 1e-7 eV). The edge of m_1 in a bin lies in [c, p], and c <= p holds in every
  column.
- **H1 certifies no edge,** because its gate fired.
  - Its lowest strict passes come, in every bin except D_6, from points found in H2 and evaluated in H1
    (cross-history points), so they coincide with H2's.
  - D_6's 1.39 meV is H1's own stage-1 pass.
- **The tail edge.** H2's lowest strict passes all sit at or within 0.03 of the tail edge z_start = 3, as in Test BAU.
  The lowest interior strict passes (z_start < 2.9) are up to 1 meV higher.
- **m_bb** at the lowest strict passes is 0.4-2.8 meV.

### Reliability and the readings

**H1: the gate FIRED.**
- 17 leading candidates, of which 3 were overturned (r = 0.18). All three are last cells of their prefixes: 3 of 7
  (r_last = 0.43 > 0.2).
- So every H1 exclusion is void in the decisive reading.
- The three cells:
  - D_1 M_3: stage 1 FAIL, stage 2 THEORY-LIMITED; a point reaches R_thr/3.
  - D_3 M_2: FAIL in both stages, but the stages disagree (best R_hi 0.0082 and 0.116).
  - D_4 M_1: FAIL in both stages, but a non-search point reaches R_thr/3 (known-point diagnostic). Final status
    FINE-TUNED-ONLY.

**H2: the gate passed.**
- 18 leading candidates, of which 1 was overturned (r = 0.06); last cells 1 of 6 (r_last = 0.17).
- The overturned cell is D_4 M_1: stage 1 FAIL, stage 2 FINE-TUNED-ONLY, and a point reaches R_thr/3. This lowered
  H2's D_4 edge from 2 to 1 meV.
- Of 19 tested stage-1 exclusions, 2 were overturned. The other is D_6 M_0: stage 1 EMPTY, not a leading candidate, and
  the cell holds an accepted point from another source.

**The other readings.**
- **Primary reading** (without the gate): DELTA-DEPENDENT/MAJOR in both histories.
- **Strict reading** (a history's exclusions are voided if any of its tested stage-1 exclusions is overturned):
  UNDECIDED in both.
- **Rule variants** (reported only):
  - H1 is UNDECIDED under RV-HIER10, RV-TUNE100 and RV-SEQ;
  - H2 is DELTA-DEPENDENT/MAJOR under all three, with DESI CTCCCCCC.
- **H2's MAJOR pairs** (Sigma(c_a) - Sigma(p^rob_b) >= 1 meV): (0,5), (0,6), (0,7), (1,4), (1,5), (1,6), (1,7), (2,4),
  (2,5), (2,6), (2,7), (3,5).

### Against the expectations (sec. 4)

| expectation | prior | outcome |
|---|---|---|
| every strict pass has vt > 0 | 97 % | yes: 0 strict passes with vt < 0 |
| floor label DELTA-DEPENDENT (MAJOR 35 %) / UNDECIDED | 50 % / 35 % | H2 DELTA-DEPENDENT/MAJOR, H1 UNDECIDED |
| ROBUST | 20 % | no |
| T in both histories for some delta bin | 20 % | no: T only in H2's D_1 |
| an overturned tested stage-1 exclusion in some history | 60 % | yes, in both |
| the gate fires in at least one history | 35 % | yes, in H1 |

### What it means (sec. 5)

**In H2, T0 with P_F makes a correlated (delta, Sigma m_nu) statement.**
- For delta in 124-244 deg the certified edge gives Sigma m_nu >= 62.4-64.2 meV.
- For delta in 154-184 deg, Sigma m_nu >= 64.2 meV: at or above DIP's D2 bound (DESI code T).
- At the NuFIT best fit, delta = 212 deg (D_2), the edge lies in [4.00, 4.09] meV, i.e. Sigma m_nu in [63.8, 64.0] meV,
  just under that bound.
- For delta in 304-364 deg there is no certified edge, and strict passes reach Sigma m_nu = 60.2 meV.

**It is not robust.**
- In H1 the second search overturned the ends of three of seven candidate prefixes, so H1 certifies nothing.
- Its strict passes show the same pattern, high near delta 155-215 deg and low near 300-360 deg. But a pattern of passes
  is not a certified edge.

**Observationally it is a structural feature, not a near-term test** (sec. 0.1).
- The gap is about 4 meV of Sigma m_nu, below the foreseeable cosmological resolution (sigma(Sigma) ~ 15-20 meV).
- What could matter is the T/C pattern against an upper bound near 64 meV. In H2, delta in 154-184 deg together with
  Sigma m_nu < 64.2 meV would put the construction under tension, with D2's caveats.

**Scope** (sec. 5):
- T0 with S_u = +1, P_F, the two declared histories, normal ordering;
- delta and theta_23 within 3 sigma, and theta_12, theta_13 and the splittings at their best fit;
- the exclusions are search-based, within Test BAU's vt chart.

**What it tests** (the screen of 7 Oct; START_HERE, "Since 27 September").
- It tests the triplet content that the spin-PS global form selects, together with the declared T0 and P_F.
- A generic left-right-symmetric Pati-Salam model with the same declared inputs would give the same result. The bundle's
  part is the selection of that content (notes/minimal_rep_2026-10/NOTE.md, sec. 1.2).
