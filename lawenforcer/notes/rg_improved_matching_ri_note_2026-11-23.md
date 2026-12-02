# Check RI: the benchmark's light Higgs with the couplings run with the field (23 Nov 2026)

**Status: RI-HOLDS** (frozen label, PROTOCOL_RI s.4). Refereed once (`working/referee_ri/REFEREE_RI.txt`: MAJOR REVISION
of the reading; the freeze, the controls, the label numbers and the label confirmed). Revised here; `DISPOSITIONS_RI.txt`
takes precedence.

**In short.**
- **The question.**
  - Check BV left the benchmark (GL-JN4 K1) inside the window at fixed two-loop order, with a thin margin. Over matching
    scales of 0.5-2 m_R the two-loop value moved 1.17 GeV under treatment (a) and 1.75 GeV under treatment (b), which
    adds the two-loop running. The lowest value was 1.0 GeV inside the window.
  - Check RI replaces the fixed scale by a field-dependent one: the single-scale RG improvement. At every field point the
    couplings are run to the scale at which the heavy one-loop correction vanishes. A prescription factor k is varied
    around that scale.
- **The benchmark stays in the window within a factor two of that scale.**
  - With the plane along the light direction at the vacuum's scale, as in Check BV (referee), the two-loop Higgs mass is
    125.32, 125.79 and 124.70 GeV at k = 1/2, 1 and 2. Every value is at least 2.4 GeV from either edge of the window.
  - With the plane held at m_R's light direction (the frozen method) it is 125.13, 125.60 and 125.60 GeV.
  - Either way the frozen label is RI-HOLDS.
- **The improvement does not appreciably shrink the scale dependence.**
  - The two-loop spread over k = 1/2-2 is 1.09 GeV, against 1.17 GeV at fixed scale under (a).
  - The frozen method's 0.47 GeV came from the misaligned plane at k = 2 and is withdrawn.
  - The two-loop running of treatment (b), which doubled the spread at fixed scale, is not included. The margin question
    under (b) stays open.
- **At four times the natural scale it fails.** At one loop there is no vacuum inside the couplings' range. At two loops
  (referee) a shallow vacuum gives 113.1 GeV, 9 GeV below the window.
- **B is not the missing lever.**
  - With the fields run as well as the couplings (referee, k = 1), the scalon stiffness B is 0.00815-0.00817, within
    1-3 % of the fixed-scale value. Its spread over k is much larger (max/min 1.39).
  - The frozen method's "5 % below" was an artefact of not running the fields. The Higgs mass hardly moves (0.02-0.03
    GeV).
- **The natural scale lies just below m_R:** 0.81 m_R at the k = 1 vacuum. The vacuum itself sits at 3.0 m_R, where
  Check BV found it.
- **Limits:**
  - one-loop running of the couplings;
  - one scale for all heavy states, so the k spread is a lower bound on the truncation error;
  - V2's couplings frozen (about 0.1 GeV at k = 2);
  - the fields not run in the frozen method.
- Nothing lowers the input count. The benchmark's costs (11-13 added items, two levers set with M_h in view) and its
  vacuum caveats stand.

## 1. Question and protocol

- **Why.** The author, 23 Nov: "lets do A afterwards" (A: upgrade the calculation, couplings run with the field). The
  record (audit HA, computation CB, the premise screen) names an RG-improved treatment of the scalon sector as the open
  way to control B and the matching.
- **Protocol.** PROTOCOL_RI.txt, frozen 2026-11-23T10:51:11Z (prefix sha256 0f5afcb8...426f; FREEZE_WITNESS_RI.txt).
  - Setting: K1's (GL-HE's 191 model, P134, K1's Majorana couplings, the tied-sign real completion). The plane is
    phi = s n + h r, with r K1's light direction at m_R. Couplings come from the engine's runs, and below m_R from
    GL-JN's referee run_below (down to 0.2 m_R).
  - The RG-improved potential at one loop is V = V0(c(tau)) + V1h(tau), at tau = tau*(phi) + ln k, where tau* solves
    V1h = 0. V1h is heavy-only (the record's convention), and m_t^2 is held fixed and tuned at the vacuum.
  - Two loops add V2 (computation CB's matching mode) at the same field-dependent scale, with its couplings frozen at
    the one-loop vacuum's scale.
  - The vacuum, tuning and formula (b) use computation CB's functions. M_h = mh_of(lambda, mu at the vacuum).
  - k in {1/2, 1, 2} decides the label; k = 4 is reported.

## 2. What was built (working/)

- `ri_common.py`: the engine and K1 (as Check BV); couplings at any scale; a fast plane, i.e. computation CB's
  PlanePotential at one loop with the couplings set at any scale from basis Hessians computed once; and the RG-improved
  potential, with the root-finding for tau* and a counter for scales outside the couplings' range.
- `ri_controls.py` (RI-C1, RI-C2); `ri_run.py` (one k: one loop, RI-C3 at k = 1, two loops); `ri_score.py`.
- Check BV's `bv_lib` (computation CB's vacuum, tuning and formula (b)) and computation CB's `cb_lib` are imported
  read-only.
- The referee's scripts (`working/referee_ri/`) supply the aligned plane (`ref_ri_dir.py`), k = 4 at two loops
  (`ref_ri_k4.py`), the fields run (`ref_ri_gamma.py`), the freezing check (`ref_ri_freeze.py`) and the diagnostics
  (`ref_ri_diag.py`).
- **Departures** (DISPOSITIONS_RI):
  - (a) k = 4 at two loops: the protocol's freeze scale does not exist inside the range. The run's own search was seeded
    at the clamped point and stopped, which is uninformative; the referee's run supplies the reading.
  - (b) The k = 1 and 2 runs started before the controls had finished. This is allowed: the controls precede the label,
    not the runs.
  - (c) The drivers were not hashed into their outputs (DISPOSITIONS_BV F12 (b)). The current hashes are in
    DISPOSITIONS_RI, and the referee's reproductions match.
  - (d) DISPOSITIONS_MD F13's K check was not recorded here. The referee supplies it, and it passes at m_R.

## 3. Controls (all pass)

| control | what | result |
|---|---|---|
| RI-C1 | the fast plane vs computation CB's PlanePotential, V0 and V1 at m_R, three points | worst 7.4e-14 |
| RI-C2 | scale frozen at m_R: Check BV's direct one loop and two loops (a) at x = 1 reproduced | lambda -0.010600873 vs -0.010600867 (6e-9); -0.009457836 vs -0.009457850 (1.4e-8) |
| RI-C3 | tau* at the k = 1 vacuum is a unique root, V1h monotonic over tau* +-1 | one sign change, monotonic |
| referee D | the fast plane at tau = ln 2, ln 1/2, -0.214 vs CB's PlanePotential built at c(tau) | worst 5.1e-15; couplings continuous at tau = 0 (8.5e-12) |
| referee A, R | formula (b) at the stored vacua | lambda within 8.4e-8 (one loop), 3.4e-8 (two loops) |

- RI-C1 and RI-C2 test tau = 0 only. The referee's D closes the tau != 0 path.
- RG consistency at the k = 1 vacuum (referee, diag B) is not a pass/fail control. It shows the omitted field anomalous
  dimension (s.7).

## 4. Results (M_h in GeV; working/*_output.txt, out/*.json, working/referee_ri/)

**Two loops, the label's quantity.**

| k | mu at the vacuum (m_R) | plane along the light direction at that scale (referee) | plane at m_R's light direction (as run) |
|---|---|---|---|
| 1/2 | 0.40 | 125.32 | 125.13 |
| 1 | 0.81 | 125.79 | 125.60 |
| 2 | 1.70 | 124.70 | 125.60 |
| spread over 1/2-2 | | 1.09 | 0.47 |
| 4 | 3.02 | - | 113.1 (referee, seeded inside the range; B_eff 0.0021) |

- **Against fixed order.** Check BV at x = 0.5, 1, 2 gave 123.75, 124.92, 124.67 under (a) and 124.98, 124.92, 123.23
  under (b): spreads 1.17 and 1.75.
  - At the top of the range RI matches BV (a): 124.70 at 1.70 m_R, against 124.67 at 2 m_R.
  - Lower down it sits 0.9-1.6 GeV higher: 125.79 at 0.81 m_R against 124.92 at m_R, and 125.32 at 0.40 m_R against
    123.75 at 0.5 m_R.
  - So the lowest value is 2.5 GeV above the lower edge, against 1.55 (a) and 1.03 (b) at fixed scale. But the spread is
    about the same, and (b)'s two-loop running is absent here. At fixed scale it lowered the 2 m_R value by 1.4 GeV.
- **The aligned plane** moves the light quartic, mostly through Lam_eff. The vacuum (2.973, 3.014, 3.151 m_R) and B_eff
  do not move (the vacuum to 6e-4 m_R, B_eff to 0.1 %).
- **Other checks of the two-loop values** (referee):
  - with the fields run, k = 1: 125.57;
  - with V2 frozen at the two-loop vacuum's scale, k = 2: 125.48 (as run 125.60).
- **k = 4.**
  - At one loop there is no vacuum inside the couplings' range. The run's search went to s = 38.9 m_R, with the scale
    pinned at Lambda_b on 1964 evaluations. V(s, 0) falls monotonically over 0.8-28 m_R (referee).
  - At two loops, seeded from the k = 2 two-loop vacuum with V2 frozen at that seed's scale (referee), there is a shallow
    vacuum at s0 2.79 m_R with M_h 113.1 GeV.
  - A barrier near 6.4 m_R separates it from a runaway beyond 8 m_R, where V2's frozen couplings are 1-2 e-folds off.

**One loop** (as run; not re-run with the aligned plane).
- 125.51, 124.98, 123.36 GeV at k = 1/2, 1, 2. The vacuum is at 3.120, 2.985, 3.615 m_R, and the scale at the vacuum is
  0.42, 0.81, 1.94 m_R.
- Spread 2.15 GeV, against Check BV's 4.16.

**The scale.** At k = 1 the improved scale at the vacuum is mu* = 0.807 m_R (tau* = -0.214). The vacuum is at 2.985 (one
loop) and 3.014 m_R (two loops), against Check BV's 2.982 and 3.047.

**B, the scalon stiffness.**
- As run, B_eff is read in a non-canonical coordinate, because the fields are not run (DISPOSITIONS_RI F3).
- With the fields run (referee, k = 1) it is 0.00815 at one loop and 0.00817 at two, within 1-3 % of Check BV's 0.00796
  and 0.00804 at m_R. The scalon mass at k = 1, one loop, is 0.762 m_R (BV 0.752).
- It is not stabilised over k.
  - Two-loop B_eff is 0.00842, 0.00758, 0.00607 at k = 1/2, 1, 2 (max/min 1.39; BV (a) 1.25), and 0.0021 at k = 4.
  - The scalon mass is 0.772, 0.742, 0.694 m_R (max/min 1.11; BV (a) 1.05).
- So the RG improvement does not supply the record's other lever, a larger B (Ranking RK).

## 5. Labels (frozen, PROTOCOL_RI s.4)

- At k = 1/2, 1 and 2 the two-loop RG-improved M_h is in the window, each with a vacuum: **RI-HOLDS**.
- It holds under every referee variant. The lowest value is 124.70 GeV.

## 6. Predictions (PROTOCOL_RI s.5, scored as written; DISPOSITIONS_RI)

- Q1, the controls pass (85 %): **TRUE.**
- Q2, mu* within a factor 1.5 of m_R (70 %): **TRUE** (0.807).
- Q3, the one-loop k = 1 value within 1 GeV of 124.56 (60 %): **TRUE** (124.98). The stated estimate behind it (B up by
  about 10 %) was too large: with the fields run, B is within 1-3 % of the fixed-scale value.
- Q4, the two-loop k spread below 1.17 GeV (40 %): **TRUE** as written (0.47). It is also TRUE under the aligned
  convention (1.09), but only by 0.08 GeV, inside the freezing uncertainty.
- Q5, the label (HOLDS 55 %): **RI-HOLDS.**
- Q6, a two-loop vacuum at k = 4 (35 %): **NOT SCORABLE AS DESIGNED.** No one-loop vacuum inside the range fixes V2's
  couplings. It is TRUE under the referee's extension (a vacuum, M_h 113.1 GeV).
- Q7, nothing lowers the count (99 %): **TRUE.**

## 7. Limits

- **Running.** All couplings run at one loop. Two-loop running enters only through V2's explicit scale dependence, not
  through beta2, which is what treatment (b) added in Check BV. At fixed scale (b) lowered the 2 m_R value by 1.4 GeV.
- **One scale.** All heavy states share one scale, though their masses span about 1.5 orders in m^2. The k spread is
  therefore a lower bound on the truncation error.
- **The fields are not run** (the frozen method): the field anomalous dimension is omitted.
  - The RG-consistency residual at the k = 1 vacuum is +0.058 against an explicit running of 1.21 (4.8 %). It splits
    into the gamma term +0.045, the light states +0.002 and the fixed m_t^2 +0.011.
  - M_h moves 0.02-0.03 GeV when the fields are run (k = 1, referee). B_eff, K_eff and Lam_eff as run are non-canonical.
- **The plane direction.** The frozen method holds r at m_R's light direction, which is 0.025-0.108 rad off the light
  direction at the vacuum's scale. The aligned plane moves the two-loop M_h by +0.19 to -0.90 GeV (referee). The one-loop
  values were not re-run with it.
- **V2's couplings** are frozen at the one-loop vacuum's scale. The mismatch is up to 0.13 e-fold at the two-loop vacuum
  (k = 2), worth -0.12 GeV there (referee), and smaller at k = 1/2 and 1.
- **m_t^2** is held fixed. The s^2 term it induces does not run: about 2e-4 in lambda, under 0.1 GeV (the referee's
  estimate, not a run).
- **The heavy-only convention.** The light states' loops are in the running but not in V1h (+0.002 in the residual
  above).
- **Clamping.** Four clamped evaluations at k = 1/2 lie at small-field scan points (s = 0.94-1.40 m_R), not at the vacuum
  or the formula-(b) stencil.
- **The setting** is taken as given, f3 included. The frozen V0 read-out is not used, since it is not sign-safe.
  DISPOSITIONS_MD F13's K check passes at m_R (referee).

## 8. What it means for the record

- With the couplings run with the field, the benchmark's light Higgs stays inside the window within a factor two of the
  natural scale: 124.7-125.8 GeV at two loops, with the light direction at the vacuum's scale. Frozen label RI-HOLDS.
- The RG improvement does not make it more robust.
  - The two-loop spread (1.09 GeV) is about fixed order's under (a) (1.17 GeV).
  - The values sit higher at the low end, so the lowest is 2.5 GeV above the lower edge.
  - But the two-loop running is absent here, and at fixed scale it took 1.4 GeV off the 2 m_R value.
  - So Check BV's thin-margin concern is answered under (a) only.
- Beyond a factor two the treatment fails, as fixed order did: at k = 4 two loops give 113 GeV (Check BV: no vacuum at
  4 m_R).
- B is not enlarged (within 1-3 % with the fields run). The light Higgs works through the E lever, as before, and E's
  direction is an input (Scoping MD).
- What would settle the margin under (b): the two-loop running inside the RG-improved potential, with the fields run and
  the plane aligned, and ideally more than one scale for the heavy thresholds. None of this changes the count.
- Nothing lowers the input count. The papers are not edited.

## 9. Record lines applied (after the referee)

- Dated riders:
  - `../gl_mechanisms_2026-11-06/NOTE.md` (the result and F13's K check);
  - `../higgs_mechanism_ranking_2026-11-22/NOTE.md` (Rider 3);
  - `../premise_inventory_2026-11-16/NOTE.md` (Rider 10);
  - `../benchmark_check_bv_2026-11-22/NOTE.md`.
- Memory.
- Nothing else is edited.

## Rider, 23 Nov 2026 (check VC; appended, the lines above are unchanged)

- `../vacuum_caveats_vc_2026-11-23/` (refereed once; `DISPOSITIONS_VC.txt` F6 takes precedence) finds a one-loop
  analogue of F1.
  - At a fixed scale the one-loop light doublet is rotated from the tree light direction: 0.05 rad at m_R, 0.17 rad at
    2 m_R.
  - Tuning along the tree direction leaves the light doublet tachyonic off the plane.
- RI's aligned plane uses the tree light direction (the lowest eigenvector of V4''(n)) at the vacuum's scale, so it does
  not include this.
- VC's estimate at fixed scale: the matched quartic moves by +0.0002, +0.0008 and +0.0046 at 0.5, 1 and 2 m_R, about
  +0.05, +0.25 and +1.4 GeV at one loop. RI's values were not re-derived.
- The re-run along the one-loop light direction that VC names covers RI's aligned plane too.

## Rider 2, 23 Nov 2026 (check LD; appended, the lines above are unchanged)

- The aligned two-loop values re-run along the one-loop light direction: `../light_direction_ld_2026-11-23/` (refereed
  once; `DISPOSITIONS_LD.txt` takes precedence). Frozen label LD-RI-HOLDS (this note's rules).
  - M_h is 125.30, 125.89 and 126.18 GeV at k = 1/2, 1, 2, against the aligned 125.32, 125.79 and 124.70. The direction
    is 0.076, 0.017 and 0.146 rad from the aligned one at the vacuum's scale.
  - The spread is 0.88 GeV (aligned: 1.09). Every value is at least 2.0 GeV from either edge.
- The RG-improved potential's extra doublet term (proportional to d_tau V; kappa +0.20 and -0.36 at k = 1/2 and 2) is
  not included. LD's referee computed it: -0.07 GeV at k = 2, so about 126.11 GeV.
- The conclusions here (RI-HOLDS; no gain in scale dependence over fixed order; B not a lever) stand.
