# Test BAU-E: does the Test BAU pass depend on the tail edge? -- frozen protocol (29 September 2026)

*Written at the author's request ("run the edge-case follow-up check first"), after Test BAU run 1
(SR/RESULTS_2026-09-29_testBAU_baryogenesis.md, results section, caveat 1). Everything above the marker line is frozen
at the freeze; results are appended below it, verdict first, deviations recorded there. SR = spectral_route_2026-09/.*

## 0. Question, status and rules

### 0.1 The question

Test BAU run 1 gave the decisive card T0-P(real) a PASS in both histories. Of its strict passing points (HIERARCHICAL
and not TUNED), 6 of 7 in H1 and 22 of 24 in H2 put the producing state at z_start = M/T_c within 0.025 of 3, the edge
of the frozen tail rule (a stage with z_start > 3 is a tail stage and cannot carry a PASS). The search pushes the
producer there because the CP asymmetry grows with its mass. Interior strict passes exist (H1: z_start 1.21, R_lo 1.58;
H2: z_start 2.88, R_lo 3.47 and z_start 1.70, R_lo 1.04). Two questions:

- **E1 (boundary).** Is there still a PASS when the tail rule is stricter, so that no stage with z_start > 2
  (primary) or z_start > 1 (variant) can carry it?
- **E2 (starting temperature).** Do the run-1 strict passes survive when the histories' starting temperatures move by
  x/1.4 (primary) and x/2 (secondary), with the tail classification held fixed?

### 0.2 Not blind

- This test was designed after Test BAU run 1 was read: its verdict, its strict-pass list, the edge concentration and
  the interior passes quoted above. The expectations of sec. 4 are written before any E computation.
- Before the freeze no E1 search was run and no T0 point was evaluated at a changed temperature or tail rule. The
  pre-freeze dry runs used synthetic textures, except control C1, which re-evaluates the run-1 strict passes
  unchanged and so reproduces numbers already recorded in run 1 (no new T0 quantity).
- Not refereed: this follow-up reuses Test BAU's refereed machinery unchanged, and its two changes (the tail threshold
  and the scaled histories) are checked directly by controls C1-C3.

### 0.3 What is inherited

- Everything in the Test BAU protocol above its marker (prefix sha256 08e76264...f13e): conventions, inputs, cards,
  histories, stages, the scheme, the bracket, the overlap and heavier-state rules, the labels, the search diagnostics
  and the sizes, except the two changes of sec. 1.
- The Test BAU scripts, unchanged. The new scripts import them and change only module constants at run time, inside
  each process that evaluates: the tail threshold TAIL_Z, the scan seeds S_SCAN, and added history entries.

### 0.4 Pins

| item | sha256 |
|---|---|
| Test BAU protocol prefix | 2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63 |
| SR/scripts/bau_common.py | 06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da |
| SR/scripts/bau_controls.py | ea33a0eaf0dc0d581376a7ebaabbbec90e0251c08901f1418124d5e28e93b66d |
| SR/scripts/bau_run.py | ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621 |
| SR/results/bau_run_run1.json (the E2 points) | bac736816bc79ae52d68735c11b1d58250c82f95a0a2cf911837d21cd82df886 |

### 0.5 Rules

1. **Freeze.** As Test BAU rule 1, for this file: the prefix is the raw bytes up to and including the last line of this
   frozen text (the marker line, which begins "(Results follow below"); the marker occurs once; every script
   recomputes the sha256 and aborts on mismatch.
2. **Runtime and logs.** As Test BAU rules 2 and 4 (CPython 3.12.14 with SR/scripts/_deps; ASCII output; a log per
   script and run, never overwritten; JSON records).
3. **Order.** bau_edge_controls.py first; bau_edge_run.py aborts unless the controls JSON of the same run and prefix
   records every control passing.
4. **Seeds.** E1 scans: S + 100000 card + 10000 variant + 1000 draw + 10 class + history, with card 0 (T0-P),
   variant 0 (z_tail = 2) and 1 (z_tail = 1), draw 0, history 0 (H1) and 1 (H2), S_A = 20260929200000,
   S_B = 20260929700000 (disjoint from Test BAU's). Calibration draws seed + 7, as in Test BAU. E2 has no random draw.
   Synthetic textures of the controls: numpy default_rng(20260929900 + 10 k) for control Ck.
5. **BROKEN, INCOMPLETE.** As Test BAU rule 7 (verdict lines "Test BAU-E: BROKEN" and "Test BAU-E: INCOMPLETE (...)").
   Tolerances, grids, seeds, sizes and rules never change after the freeze.
6. **Workload.** Fixed by this protocol; a slower run is not cut.

## 1. The two parts

### 1.1 E1: a stricter tail boundary (decisive)

- Card T0-P(real), histories H1 and H2 exactly as frozen in Test BAU; the full Test BAU scan and bracket with the
  primary sizes (16, 32, 8, 32, 4) and seeds A and B.
- One change: a stage is a tail stage iff z_start = M/T_c > z_tail or M > m_R/3, with z_tail = 2 (E1-2, primary) and
  z_tail = 1 (E1-1, variant) instead of 3. The change reaches every place the tail set enters: the fast objective's
  core (J_pass), the exact bracket (R_core,lo and R_core,hi), the pass rule (R_core,lo >= R_thr/2) and the
  THEORY-LIMITED reason "tail".
- Labels per history and the card's primary label (the better of its two histories) as in Test BAU sec. 3.
- **EDGE-ROBUST** iff the E1-2 primary label is PASS; **EDGE-DEPENDENT** otherwise. The E1-1 label is reported.
- Reported for each E1 job: the passing and strict counts; the best strict R_lo with its producer's z_start, class,
  vt and neutrino observables; the number of strict passes with z_start < z_tail - 0.1; the strict ranges of m_1,
  Sigma m_nu, m_bb and vt.

### 1.2 E2: moved starting temperatures

- Points: the strict passing points of T0-P(real) in Test BAU run 1 (7 in H1, 24 in H2), with their chart coordinates
  and branch classes as recorded in SR/results/bau_run_run1.json.
- Histories: H1(x) has T_starts = x (T_g/1.4, T_g, 1.4 T_g), central temperature x T_g, thermal initial N; H2(y) has
  T_RH = y 1e12 GeV, zero initial N. Scale factors x, y in {1/2, 1/1.4, 1, 1.4, 2}.
- The tail classification is held at run 1's (M/T_c,orig > 3 or M > m_R/3), implemented as TAIL_Z = 3/x (3/y) with
  the scaled central temperature. The staging (M/T_start <= 30), z0, the bracket, the central configuration and every
  flag follow the scaled temperatures as in Test BAU.
- Per point and factor: R_lo, R_hi, R_core,lo, whether the point passes (Test BAU's pass rule) and whether it is
  strict (also HIERARCHICAL and not TUNED).
- **TEMPERATURE-ROBUST** (per history) iff some point is a strict pass at every factor in {1/1.4, 1, 1.4};
  **TEMPERATURE-FRAGILE** otherwise. Reported: the number of points strict at all three, and at all five factors.

## 2. Controls (all must pass before bau_edge_run.py runs)

- **C0 pins**: this file's prefix hash and marker; the Test BAU prefix hash; the sha256 of the three Test BAU scripts
  and of bau_run_run1.json as in sec. 0.4; Test BAU's K0 checks (runtime versions and settings, dip_run.json, typed
  inputs).
- **C1 reproduction**: with nothing changed (z_tail = 3, x = y = 1) the exact evaluation of every E2 point reproduces
  its run-1 R_lo, R_hi, R_core,lo and R_c to 1e-9 relative, and its strict flag.
- **C2 tail override**: inside a worker process of the pool (the override must reach the workers), for z_tail in
  {1, 2, 3} and both histories, on 20 synthetic type-I spectra (Dirac masses log-uniform in [1, 100] GeV for H1 and
  [0.3, 10] GeV for H2, so that heavy states fall near the thresholds; at least 5 of the 20 must have a state with
  1 < z_start <= 3): the exact evaluator's tail set equals {i : M_i/T_c > z_tail or M_i > m_R/3}, and the module
  constant read by the fast evaluator equals z_tail.
- **C3 temperature bookkeeping**: for H1(x) and H2(y) at the five factors, on 20 synthetic spectra (drawn as in C2
  for the history's family): the exact
  evaluator's tail set equals the run-1 classification (M_i/T_c,orig > 3 or M_i > m_R/3), and its central staged set
  equals {i : M_i/T_c,scaled <= 30}.

## 3. Verdict line

"Test BAU-E: E1 z_tail 2 T0-P(real) <label> [H1 <label>, H2 <label>] -> EDGE-ROBUST|EDGE-DEPENDENT; z_tail 1
<label> [H1 <label>, H2 <label>]; E2 H1 TEMPERATURE-ROBUST|TEMPERATURE-FRAGILE (strict at x/1.4: n/7, at x/2: n/7),
H2 TEMPERATURE-ROBUST|TEMPERATURE-FRAGILE (n/24, n/24)".

## 4. Expectations (priors, written before any E computation)

- The run-1 strict passes have strongly washed-out producers (K 53-160). Strong washout makes the final asymmetry
  insensitive to where a stage starts, as long as it starts before the washout freezes out (z ~ 8 at K ~ 60), and the
  CP asymmetry grows roughly like M. So the best R at z_tail = 2 should be about 2/3 of run 1's (H1 ~8, H2 ~4.5) and
  about 1/3 at z_tail = 1 (H1 ~4, H2 ~2.3); and moving the starting temperature by x/1.4 should change R by far less
  than a factor 2.
- E1-2 PASS 70 %; E1-1 PASS 55 %; E2 H1 TEMPERATURE-ROBUST 75 %; E2 H2 TEMPERATURE-ROBUST 70 %.

## 5. What the outcomes mean

- **EDGE-ROBUST and TEMPERATURE-ROBUST in both histories.** The Test BAU pass does not rest on the tail edge or on the
  exact starting temperatures; cite it with Test BAU caveats 2-5.
- **EDGE-DEPENDENT.** The pass needs producers with 2 < z_start <= 3, where the production is most sensitive to the
  idealised start of the history; cite Test BAU as "PASS at the tail edge only".
- **TEMPERATURE-FRAGILE in a history.** That history's pass depends on its declared temperature to within x/1.4; say
  so where the pass is cited.

## 6. Scripts, outputs, budget

- SR/scripts/bau_edge_common.py (pins, start-up, overrides, E2 evaluator), bau_edge_controls.py (C0-C3 ->
  SR/results/bau_edge_controls_runN_output.txt, bau_edge_controls.json), bau_edge_run.py (E1 and E2 ->
  SR/results/bau_edge_run_runN_output.txt, bau_edge_run.json, and a per-job checkpoint).
- Worker pool of 8 processes. Budget (estimates, not rules): controls ~10 min; the run ~1 h wall (4 E1 jobs of about
  50 min each, 31 E2 point jobs of about 1 min each).

(Results follow below; nothing above this line was edited after the run.)

## Results (run 1, 29 September 2026)

### Verdict under the frozen rules

```
Test BAU-E: E1 z_tail 2 T0-P(real) PASS [H1 PASS, H2 PASS] -> EDGE-ROBUST; z_tail 1 PASS [H1 PASS, H2 PASS]; E2 H1 TEMPERATURE-ROBUST (strict at x/1.4: 2/7, at x/2: 2/7), H2 TEMPERATURE-ROBUST (22/24, 21/24)
```

**EDGE-ROBUST, and TEMPERATURE-ROBUST in both histories: the Test BAU pass does not rest on the tail edge or on the
exact starting temperatures** (sec. 5: cite it with Test BAU caveats 2-5).

- The run: controls C0-C3 ALL PASS (C1 reproduced the 31 run-1 strict passes exactly); bau_edge_run run 1
  22:38-23:25 (2803 s, pool of 8), 35 tasks, none failed, envelope fallbacks 0. No code or text above the marker
  changed after the freeze; no deviations.
- Against the priors (sec. 4): E1-2 PASS (70 %), E1-1 PASS (55 %), E2 H1 and H2 TEMPERATURE-ROBUST (75 %, 70 %).

### E1: stricter tail boundary

| z_tail | history | label | passing / accepted | strict | best strict R_lo (R_hi) | its producer's z_start | its class, vt (GeV) |
|---|---|---|---|---|---|---|---|
| 3 (Test BAU run 1) | H1 | PASS | 103 / 412 | 7 | 12.2 (20.5) | 3.000 | 11, +3.3e-11 |
| 3 (Test BAU run 1) | H2 | PASS | 47 / 415 | 24 | 6.84 (14.1) | 3.000 | 2, -5.0e-10 |
| 2 | H1 | PASS | 86 / 417 | 5 | 10.3 (20.0) | 1.986 | 11, +4.0e-11 |
| 2 | H2 | PASS | 40 / 412 | 17 | 3.35 (7.03) | 2.000 | 2, -5.0e-10 |
| 1 | H1 | PASS | 61 / 415 | 7 | 4.98 (13.6) | 1.000 | 2, -5.0e-10 |
| 1 | H2 | PASS (MARGINAL) | 31 / 413 | 1 | 1.42 (3.75) | 1.000 | 11, +6.7e-11 |

- With each tightening the search again puts the producer at the new boundary: every strict pass has its producer's
  z_start within 0.02 of z_tail. The CP asymmetry grows with the producer's mass, so the strongest passes use the
  heaviest producer the rule allows, and the best strict R_lo falls with the allowed mass: H1 12.2 -> 10.3 -> 4.98,
  H2 6.84 -> 3.35 -> 1.42 as z_tail goes 3 -> 2 -> 1 (faster than the mass itself in H2: 0.49 and 0.21 against 2/3
  and 1/3).
- So the pass does not need producers near z_start = 3: it survives a tail rule stricter by a factor 3 in z_start,
  with H1 keeping a margin (R_lo 4.98) and H2 becoming MARGINAL.
- Strict ranges at z_tail = 2: H1 m_1 5.7-7.5 meV, Sigma m_nu 66.6-69.7 meV, m_bb 1.5-4.2 meV, vt > 0 (3.8e-11 to
  6.0e-11 GeV); H2 m_1 3.4-23 meV, Sigma m_nu 63-103 meV, m_bb 0.6-17 meV, vt of both signs (classes 2, 11, 15).
  Several strict passes (class 2) again sit at the |vt| soft edge 5e-10 GeV. No strict pass uses the heavier-state
  widening; envelope fallbacks 0.

### E2: moved starting temperatures

- H1 (thermal): the best run-1 strict point (R_lo 12.2 at x = 1) and the interior one (z_start 1.21, R_lo 1.58) stay
  strict passes at every factor from x/2 to x2 (R_lo 8.6-13.4 and 1.37-2.22). The other five H1 points, all at the
  run-1 edge, pass for x <= 1 but are flagged DL2 at x >= 1.4: the Delta L = 2 integral scales with the starting
  temperature and crosses its frozen threshold 1 (0.77-0.91 at x = 1, 1.08-1.27 at x = 1.4), while their R_lo stays
  at 2-4 R_thr with exp(-I) folded in. The tail classification never changed (checked in every row).
- H2 (zero initial N): 21 of the 24 points are strict passes at all five factors (T_RH from 5e11 to 2e12 GeV); R_lo
  falls slowly as T_RH rises (the best 7.2 -> 6.0 over the factor 4). Three weak points (R_lo 1.0-1.6 at y = 1,
  among them the interior point at z_start 1.70) drop just below R_thr at the hottest starts.

### What this changes in the Test BAU caveats

- Caveat 1 (tail-boundary concentration) is answered: the pass survives a tail rule stricter by a factor 3 in
  z_start (MARGINAL in H2 at z_tail = 1), and the run-1 strict passes survive moving the starting temperatures by
  x/2 in H2 and in H1 wherever the Delta L = 2 flag stays below its threshold.
- Unchanged: the histories are declared idealisations; the strongest passes use the heaviest producer allowed;
  several strict passes sit at the |vt| soft edge; the mechanism is PS-generic; in H1 the Delta L = 2 flag, not the
  asymmetry, limits hotter starts.

### E2 table (R_lo at each scale factor; * strict pass, + pass but not strict)

| history | point | z_start at x = 1 | x/2 | x/1.4 | x1 | x1.4 | x2 |
|---|---|---|---|---|---|---|---|
| H1 | 0 | 3.000 | 6.82* | 7.12* | 5.54* | 3.9 DL2 | 2.3 DL2 |
| H1 | 1 | 3.000 | 9.86* | 13.4* | 12.2* | 10.6* | 8.62* |
| H1 | 2 | 3.000 | 6.24* | 6.87* | 5.3* | 3.69 DL2 | 2.14 DL2 |
| H1 | 3 | 3.000 | 7.07* | 7.36* | 5.9* | 4.34 DL2 | 2.74 DL2 |
| H1 | 4 | 3.000 | 6.03* | 6.22* | 4.93* | 3.56 DL2 | 2.19 DL2 |
| H1 | 5 | 1.210 | 2.22* | 1.92* | 1.58* | 1.37* | 1.37* |
| H1 | 6 | 3.000 | 6.2* | 6.62* | 5.15* | 3.62 DL2 | 2.14 DL2 |
| H2 | 0 | 3.000 | 7.2* | 7.09* | 6.84* | 6.5* | 6.03* |
| H2 | 1 | 3.000 | 6* | 5.95* | 5.71* | 5.39* | 4.95* |
| H2 | 2 | 3.000 | 2.12* | 2.05* | 1.95* | 1.83* | 1.65* |
| H2 | 3 | 3.000 | 1.92* | 1.78* | 1.62* | 1.41* | 1.15* |
| H2 | 4 | 3.000 | 2.18* | 1.98* | 1.74* | 1.45* | 1.11* |
| H2 | 5 | 3.000 | 2* | 1.8* | 1.57* | 1.3* | 0.974 |
| H2 | 6 | 3.000 | 1.45* | 1.27* | 1.07* | 0.845 | 0.59 DL2 |
| H2 | 7 | 3.000 | 5.29* | 4.99* | 4.61* | 4.13* | 3.5* |
| H2 | 8 | 3.000 | 5.12* | 4.83* | 4.47* | 4.01* | 3.4* |
| H2 | 9 | 3.000 | 4.38* | 4.15* | 3.86* | 3.49* | 3* |
| H2 | 10 | 3.000 | 6.72* | 6.34* | 5.86* | 5.25* | 4.44* |
| H2 | 11 | 3.000 | 5.62* | 5.26* | 4.81* | 4.25* | 3.53* |
| H2 | 12 | 3.000 | 4.56* | 4.22* | 3.8* | 3.29* | 2.64* |
| H2 | 13 | 2.881 | 4.19* | 3.86* | 3.47* | 2.98* | 2.38* |
| H2 | 14 | 3.000 | 6.65* | 6.63* | 6.37* | 6.03* | 5.56* |
| H2 | 15 | 2.975 | 4.91* | 4.72* | 4.48* | 4.17* | 3.74* |
| H2 | 16 | 3.000 | 4.32* | 4.28* | 4.07* | 3.8* | 3.43* |
| H2 | 17 | 3.000 | 7.46* | 7.14* | 6.73* | 6.19* | 5.46* |
| H2 | 18 | 3.000 | 6.64* | 6.36* | 5.99* | 5.51* | 4.86* |
| H2 | 19 | 3.000 | 6.21* | 5.88* | 5.48* | 4.96* | 4.26* |
| H2 | 20 | 3.000 | 4.84* | 4.46* | 3.99* | 3.43* | 2.72* |
| H2 | 21 | 1.696 | 1.34* | 1.2* | 1.04* | 0.858 | 0.741 |
| H2 | 22 | 3.000 | 5.57* | 5.21* | 4.77* | 4.21* | 3.5* |
| H2 | 23 | 3.000 | 5.1* | 4.79* | 4.41* | 3.93* | 3.3* |
