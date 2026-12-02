# Check BV: the benchmark through the direct matching and two loops (22 Nov 2026)

**Status: BV-HOLDS** (frozen rules, PROTOCOL_BV s.4, K1; with (C-b) extracted at 2 m_R per deviation D2; the same under
D3's readings and under treatment (a) alone). K2 reads the same. Refereed once (`working/referee_bv/REFEREE_BV.txt`,
MINOR REVISION: the label confirmed, the reading revised). Revised here; `DISPOSITIONS_BV.txt` takes precedence.
Deviations D1-D3 in `DEVIATIONS_BV.txt`.

**In short.**
- Ranking RK's only working light-Higgs mechanism is the benchmark on its parity-complete boundary (GL-JN4 K1, 124.75
  GeV with dK1). It has now been through the two checks that found B1's points unstable: audit HA's direct matching at
  several scales, and computation CB's two-loop potential.
- **The record's formula is confirmed at m_R.** The direct one-loop matching (audit HA's method, dK1 and the one-loop
  light piece automatic) gives lambda = -0.01060 against the record's -0.00998: M_h 124.56 against 124.75 GeV. The whole
  gap comes from the scalon stiffness: the actual curvature B_eff against the GW coefficient the record holds.
- **One loop alone is not scale-stable here either.** From x = mu/m_R = 0.5 to 2 the direct one-loop M_h runs 122.00 ->
  124.56 -> 126.16 GeV (lambda spread 0.012). At x = 0.5 it is 0.2 GeV below the window.
- **At two loops it stays inside the window over x = 0.5-2.**
  - With computation CB's two-loop potential the same range gives 123.75, 124.92, 124.67 GeV (treatment (a), spread
    0.0032 in lambda) and 124.98, 124.92, 123.23 GeV (treatment (b), spread 0.0064).
  - Treatment (b), the more complete one, adds to the explicit two-loop shift instead of compensating it, so it doubles
    the spread.
  - The lowest value, 123.23 GeV at x = 2, is 1.03 GeV inside the window. The residual scale dependence (1.2-1.8 GeV)
    and the spread over three extractions of the two-loop running (0.6-0.7 GeV, lowest 122.77) are the same size as
    that margin.
- K2 reads the same: 124.77 (one loop) and 125.12 (two loops) at m_R; 125.18 and 123.45 GeV under (b) at x = 0.5, 2.
- **Fixed order is good at m_R, marginal at 2 m_R, and fails at 4 m_R.**
  - V2 against |V0 + V1| at the one-loop vacuum is 0.12, 0.00002, 0.53 and 1.50 at x = 0.5, 1, 2, 4.
  - At x = 4 there is no two-loop vacuum, under (a) or (b), at both points.
  - That is where B1's points lost theirs too: at four times the matching scale. So computation CB's three-scale
    control (a vacuum at x = 1, 2 and 4) fails here as it did there.
  - What differs from B1's points is the range x = 1 to 2. The spreads there are 0.0012 (a) and 0.0057 (b), against
    more than 0.02 at three of B1's four points under (a) and two under (b); the vacuum moves x0.95, against x0.78-0.89.
- **Two departures from the frozen protocol.**
  - At m_R the tree D5 quartic is slightly negative (-3.2e-4: m_R sits where it crosses zero). With m_t^2 = 0 the
    radial mode and the nine D5 Goldstones are then tachyonic. All ten are light states of the matching, so the direct
    matching never sees them.
  - Control BV-C4 and treatment (b)'s extraction use the full potential and need tachyon-free points, so both moved to
    x = 2 (D1, D2).
  - The two-loop running itself runs fast (the s^4 coefficient x2.2 from x = 2 to 4). The label reads the same under
    both other extractions (D3).
- Nothing here lowers the input count. RK's costs and vacuum caveats for the benchmark stand.

## 1. Question and protocol

- **Why.** Ranking RK (`../higgs_mechanism_ranking_2026-11-22/`, refereed; DISPOSITIONS_RK precede) found one
  light-Higgs mechanism that works under the record's controls: the benchmark on its parity-complete boundary, Test
  GL-JN4's K1 (124.75 GeV with dK1). No candidate had been through the two checks that found the matching unstable at
  B1's points: audit HA's direct heavy-only matching re-run at several scales, and computation CB's two-loop potential.
  The author, 22 Nov: "verify the benchmark".
- **Protocol.** PROTOCOL_BV.txt, frozen 2026-11-22T18:53:40Z (prefix sha256 501dd01b...2d88; FREEZE_WITNESS_BV.txt).
  - Points: K1 primary (GL-JN4 `S2_c1_it1.json`, final boundary, Majorana couplings f_in); K2 secondary.
  - Engine: GL-HE's 191 model (`glhe_lib.make_HR('191')`; 83 PQ-neutral and 108 PQ-charged quartics, so the up-down
    doublet mixing E sits inside the couplings and runs with them). GL-JN4's engine and GL-JN's referee library are
    imported read-only; nothing in those folders is edited.
  - Scales x = mu/m_R in {0.5, 1, 2, 4}; m_R = 4.518e13 GeV. Below m_R the couplings come from GL-JN's referee
    run_below, as in the record's own scale table.
  - (A) the record's formula: GL-JN's referee own_matching (dK1 included; B held and B(mu')).
  - (B) direct one loop (audit HA's method): the actual vacuum of V0 + V1 (heavy-only) on the plane phi = s n + h r,
    m_t^2 tuned at one loop, B_eff, K_eff and Lam_eff from the potential, lambda = 4 [Lam_eff - K_eff^2/(4 B_eff)] +
    dl_mf. This includes dK1 and the record's one-loop light-quartic piece automatically.
  - (C) direct two loops, treatment (a): V0 + V1 + V2, with computation CB's V2 (S.P. Martin, hep-ph/0111209) in its
    matching mode (CB deviation D3), vacuum by CB's coarse scan and joint vacuum + tuning iteration.
  - (C-b) treatment (b) in full (CB deviation D4 (i)): the two-loop running of V0's plane coefficients, extracted from
    the RG relation on the full V1 and V2, shifts V0 by (a, b, c) ln x; the vacuum, tuning and formula (b) are redone.
  - M_h from GL-JN's referee mh_of (two-loop SM running, M_t 172.57 GeV, alpha_s 0.1180). Window 122.2-128.2 GeV.

## 2. What was built (working/)

- `bv_common.py`: the 191 engine and the benchmark points, set up exactly as GL-JN4's margin job (read-only imports in
  GL-JN4's server path order); `at_scale` gives the record's own matching at mu = x m_R and everything the direct method
  needs (couplings, light direction, lam_h, the engine's tree exchange dl_mf with zero declared E).
- `bv_lib.py`: computation CB's vacuum, tuning and formula-(b) functions, copied unchanged from cb_run (run-4 version);
  only the SM side (mh_of) is passed in. The referee found them AST-identical to cb_run's.
- `bv_flow.py`: CB's one-loop flow, anomalous dimensions, STr M^4 and full V1, with the 191 model passed in.
- `bv_run.py` (A, B, C per scale), `bv_btreat.py` (C-b), `bv_btreat_readings.py` (D3), `bv_c1.py`, `bv_c2.py`,
  `bv_c35.py`, `bv_c4.py` (controls), `bv_tachyon.py` (diagnostic D-T), `bv_score.py` (labels and predictions,
  bookkeeping only).
- Computation CB's `cb_lib`, `cb_couplings` and `twoloop_funcs` are imported read-only; they run unchanged on the 191
  basis (control BV-C2).
- The driver scripts' headers were edited after their runs to record each result (the record's practice); the
  libraries were unchanged since before every run, and the referee's reproductions match (DISPOSITIONS F12 (b)).

## 3. Controls (all pass; C4 and C6 after D1, D2)

| control | what | result |
|---|---|---|
| BV-C1 | the record reproduced: K1's engine V0 and own_matching's V0_own, x = 1 | 124.754140 GeV both, against the stored 124.75414 (worst 6e-8 GeV); K2 124.956862; the record's scale rows to 6e-8 |
| BV-C2 | CB's couplings code on the 191 basis (third tensor vs Hessian differences, symmetry, quartic_AA vs rank-3 reference, = 24 V0) | worst 3.0e-14 |
| BV-C3 | heavy-only V1 of the plane potential = GL-JN's referee OwnW 'proj' at the -lam_h v^2 shift, (v, 0) and (v, 0.03 v) | 2.9e-16, 3.3e-15 |
| BV-C4 | (mu d_mu)^2 V2 = beta1.d_c - gamma1 phi.d_phi of STr M^4/32 pi^2, full model, m_t^2 = 0 | run 1 (m_R): not run, no tachyon-free point. Run 2 (x = 2, D1): 6.3e-12 (tolerance 1e-4); beta and gamma parts both contribute |
| BV-C5 | V2g (level sums) = V2 (per state), matching mode, K1's one-loop vacuum, h = 0 and 0.02 s0 | 6.1e-12, 1.1e-12 |
| BV-C6 | treatment (b)'s quartic fit, tachyon-free points | at m_R not evaluable: no tachyon-free point (run 1's fit there, residual 3.5e-3, is not used). Run 2 (x = 2, D2): 2.6e-11 (K1), 1.2e-11 (K2); odd terms 1e-12 to 2e-10. Check at x = 4 (K1): 5.0e-12 |

- Also: V2g = V2 in the full mode on the 191 model (<= 4.3e-16 at x = 2 for K1 and K2 and at x = 4 for K1; 5e-16 at
  m_R). The readings script's re-run of the primary reproduces bv_btreat to every printed digit at x = 0.5 and to 4.3e-8
  in lambda at x = 2 (different thread counts).
- The record's tree exchange dl_tree equals the direct method's dl_mf at every scale (-2.7e-5 to -3e-6): no double count.
  At x = 1 the direct pieces match the record's: K_eff 0.019250 against K + dK1 0.019264, Lam_eff 0.008996 against
  Lh + dl_1loop/4 0.009000. The whole (A)-(B) gap (-0.0006) is B: B_eff 0.007957, the actual curvature with m_t^2 in the
  heavy doublet masses, against the GW coefficient B_held 0.008073 (referee C-f).

**Diagnostic D-T and deviations D1-D2** (bv_tachyon.py, DEVIATIONS_BV.txt and its rider).
- At m_R the tree D5 quartic is a0 = -3.23e-4: m_R sits just below where it crosses zero (at x = 1.02; da0/dln mu =
  0.0167, against 2 B_held = 0.0161; a0 = +0.0113 at x = 2).
- With m_t^2 = 0 ten states are then tachyonic: the radial mode at 12 a0 and the nine D5 gauge Goldstones T n at 4 a0 (to
  12 digits, referee R2). None is a doublet, and the PQ-charged couplings play no part.
- All ten lie in the matching mode's light set UL, so the heavy-only V1 never sees them and V2's matching mode gives them
  m^2 = 0. The direct matching (B, C) is unaffected. With the tuned m_t^2 the heavy block has no tachyon at the one- or
  two-loop vacuum (min m^2 +0.21).
- BV-C4 and treatment (b)'s extraction use the full V at m_t^2 = 0, where cb_lib clips negative m^2 in V2 and the RG
  relation fails. They need tachyon-free points.
  - BV-C4's protocol text names no scale, so run 2 at x = 2 is within its letter (D1). Computation CB's own control V3
    also chose its scale by tachyon-freedom.
  - Treatment (b)'s extraction "at m_R" moved to x = 2, the protocol's next scale (D2). The shift is applied as frozen,
    (a, b, c) ln x from x = 1.

## 4. Results (working/bv_score_run1_output.txt; out/bv_run_K*.json, out/bv_btreat_K*.json, out/bv_btreat_readings_K1_x*.json)

M_h in GeV; lambda = lambda(m_R-matched) at mu. Record: own_matching with dK1, B held / B(mu').

**K1**

| x | record | direct one loop | two loops (a) | two loops (b) | V2/V1 (V2/\|V0+V1\|) at the 1-loop vacuum | B_eff 1-loop -> 2-loop (a) | vacuum 2-loop/1-loop |
|---|---|---|---|---|---|---|---|
| 0.5 | 124.89 / 122.97 | 122.00 (-0.01805) | 123.75 (-0.01267) | 124.98 (-0.00877) | +0.053 (0.12) | 0.00708 -> 0.00857 (+21 %) | 0.946 |
| 1 | 124.75 / 124.69 | 124.56 (-0.01060) | 124.92 (-0.00946) | = (a) | +2e-5 (2e-5) | 0.00796 -> 0.00804 (+1 %) | 1.022 |
| 2 | 125.92 / 127.83 | 126.16 (-0.00589) | 124.67 (-0.01070) | 123.23 (-0.01519) | -0.156 (0.53) | 0.00951 -> 0.00686 (-28 %) | 0.947 |
| 4 | 129.64 / 131.35 | 127.30 (-0.00250) | no vacuum | no vacuum | -0.299 (1.50) | 0.01250 -> - | - |

**K2**

| x | record | direct one loop | two loops (a) | two loops (b) |
|---|---|---|---|---|
| 0.5 | 125.09 / 123.21 | 122.26 (-0.01728) | 123.97 (-0.01199) | 125.18 (-0.00811) |
| 1 | 124.96 / 124.90 | 124.77 (-0.00993) | 125.12 (-0.00881) | = (a) |
| 2 | 126.11 / 127.98 | 126.33 (-0.00533) | 124.87 (-0.01006) | 123.45 (-0.01451) |
| 4 | 129.76 / 131.42 | 127.43 (-0.00208) | no vacuum | no vacuum |

- **Scale dependence over x = 0.5-2 (the record's own range).** M_h spread: record B(mu') 4.86 GeV, direct one loop 4.16,
  two loops (a) 1.17, (b) 1.75. In lambda: 0.012 (one loop), 0.0032 (a), 0.0064 (b).
  - The vacuum in GeV: one loop 1.43, 1.35, 1.52 e14; two loops (a) 1.35, 1.38, 1.44 e14; (b) 1.39, 1.38, 1.39 e14.
  - The scalon mass sqrt(8 B_eff) v: one loop 3.40, 3.40, 4.20 e13 GeV; two loops (a) 3.54, 3.49, 3.37 e13 GeV.
  - So under (a) two loops cancel most of the one-loop scale dependence of v (max/min 1.13 -> 1.07), the scalon mass
    (1.24 -> 1.05) and lambda. Under (b) v is steadier still (1.01), but the scalon mass less so (1.13).
  - B_eff's own scale dependence is not mostly cancelled: max/min 1.34 at one loop, 1.25 under (a), 1.29 under (b).
  - V2/V1 understates V2's weight away from m_R, where V0 and V1 nearly cancel at the GW vacuum. Against |V0 + V1|, V2 is
    0.12 at x = 0.5 and 0.53 at x = 2. At x = 2 V2's own curvatures move lambda by -0.003 and B_eff by -19 % (referee R3).
- **At m_R.** V2 at the one-loop vacuum is accidentally tiny (2e-5 of V1 at h = 0; +8.9e-3 at the two-loop vacuum).
  - Its slope moves the vacuum x1.022, and through the retuned m_t^2 it moves lambda by +0.0011 (0.36 GeV).
  - Its curvatures shift B by -3 % and K by -2 %, and cancel in lambda (+0.00006; referee R2).
- **Treatment (b).** The extraction at x = 2 gives (a, b, c) = (+6.46e-4, +1.85e-3, +4.65e-4) per e-fold (K2 within
  0.6 %).
  - Done in full it moves lambda by +0.0039 at x = 0.5 and -0.0045 at x = 2. That has the same sign as, and is nearly as
    large as, the explicit two-loop shift there (+0.0054, -0.0048), so it adds to it and doubles the spread.
  - The fixed-vacuum linearisation would give +0.0023 and -0.0023 (referee's out_static.json): the vacuum moves x0.97
    and x0.92 of the one-loop one.
- **Extraction-scale readings (D3).** At x = 4 the coefficients are (+1.42e-3, +2.60e-3, +6.40e-4): beta2 runs fast.
  The readings at K1 (bv_btreat_readings.py; M_h in GeV, lambda in brackets):

  | reading | shift at x | x = 0.5 | x = 2 |
  |---|---|---|---|
  | r0, D2's primary | beta2(x = 2) ln x | 124.98 (-0.00877) | 123.23 (-0.01519) |
  | r1 | beta2(x = 4) ln x | 125.22 (-0.00798) | 122.77 (-0.01659) |
  | r2, running from m_R | beta2 linear in ln mu through both extractions, integrated | 124.60 (-0.00998) | 123.45 (-0.01452) |

  - r2 is the reading closest to the protocol's intent (an extraction at m_R).
    - R's s^4 component is proportional to the tree D5 quartic (R(s^4)/a0 = 0.0573 and 0.0572 at x = 2 and 4), so the
      s^4 running nearly vanishes at m_R. On D3's linear model it is -1.3e-4 there.
    - The referee's linear-response estimate of the intended extraction (not a run) is about 123.7 GeV at x = 2 and
      124.7 GeV at x = 0.5.
    - r2 is also the reading closest to treatment (a) at both scales.
  - At x = 0.5, a two-octave extrapolation of beta2, the three readings differ in the sign of the s^4 shift, yet give
    124.6-125.2 GeV.
  - Treatment (b)'s own uncertainty, read off the three, is about 0.0021 in lambda (0.7 GeV) at x = 2 and 0.0020
    (0.6 GeV) at x = 0.5: about half the (a)-to-(b) shift itself (0.0045 and 0.0039).
- **x = 4.** The record's formula is already outside the window (129.6-131.4 GeV). The direct one-loop value is 127.3
  GeV, but with V2 there is no interior minimum of V(s, 0) for s/s1 in [0.30, 1.40].
  - V rises monotonically from s/s1 = 0.3: at s1, V0 + V1 = -0.011 and V2 = +0.017. The same at K2 and under (b).
  - With the one-loop m_t^2, heavy scalars are tachyonic for s/s1 <= 0.50, so the first five of the 23 scan points used
    clipped masses. Over the tachyon-free part (0.55-1.40) V still rises monotonically (referee R1). No retuned-m_t^2
    check like CB's R2 was made.

## 5. Labels (frozen, PROTOCOL_BV s.4)

- BV-HOLDS needs, at K1:
  - at x = 1 the direct one-loop and two-loop M_h in the window: 124.56 and 124.92, holds;
  - under (C-b) the two-loop M_h in the window at x = 0.5 and 2: 124.98 and 123.23, holds. (C-b) is D2's, extracted at
    2 m_R, because at m_R it cannot be computed.
- **BV-HOLDS.** K2 reads the same (124.77, 125.12; 125.18, 123.45). Under the D3 readings the label reads the same: r1
  gives 125.22 and 122.77 GeV (the lowest value of the check, 0.57 GeV inside), r2 gives 124.60 and 123.45 GeV. Under
  treatment (a) alone it reads the same too.
- The margins are thin against the method's own uncertainty: at x = 2 the lowest value is 1.03 GeV inside (0.57 under
  r1), and the residual two-loop scale dependence is 1.2-1.8 GeV (about 0.006 in lambda under (b)).
- Beside the label (s.2.6): computation CB's own control reading needs a two-loop vacuum at x = 1, 2 and 4 and a lambda
  spread <= 0.02 there. It fails at x = 4 (no vacuum), as it did at B1's points. On x = 1 and 2 alone the spreads are
  0.0012 (a) and 0.0057 (b).

## 6. Predictions (PROTOCOL_BV s.5, scored as written)

- Q1, the controls pass after debugging (85 %): **TRUE after deviations D1-D2.** C4 and C6 pass only once moved to x = 2;
  at m_R the tree D5 point is tachyonic and C6 is not evaluable. That is a protocol deviation, not debugging.
- Q2, at x = 1 the direct one-loop lambda within 0.01 of the record's with dK1 (60 %): **TRUE.** -0.01060 against
  -0.00998 (B held; -0.01018 with B(mu')).
- Q3, |V2/V1| < 10 % at x = 1 (65 %): **TRUE.** 2e-5, accidentally small at h = 0; 8.9e-3 at the two-loop vacuum (5 %
  and 16 % at x = 0.5 and 2).
- Q4, a two-loop vacuum at all four scales (55 %): **FALSE.** None at x = 4.
- Q5, the label (HOLDS 40 %, SHIFTS 35 %, FAILS 25 %): **BV-HOLDS**, the favoured branch.
- Q6, nothing lowers the input count (99 %): **TRUE.**

## 7. Limits

- Fixed order: the two-loop V with one-loop running, plus (b)'s two-loop running of V0's plane coefficients at first
  order in ln x. No resummation, no three-loop term.
- gamma2 stays absorbed in (b) and is not sized at this point. The referee's order-of-magnitude estimate is at most about
  7 % of R(s^4)/a0. R is a difference of terms 15-20 times larger, so its polynomial part rests on the scheme constants
  of V1 and of V2's single logs, which C4 and C6 do not test.
- Treatment (b) is extracted at 2 m_R, not m_R (D2), and beta2 runs fast (D3).
- V2 at leading hard-region order (CB D3): light lines massless.
  - The dropped light-heavy mixing moves lambda by +2.5e-4, +2.5e-4 and +1.5e-4 at x = 0.5, 1, 2 here (0.05-0.08 GeV;
    referee R4). The h = 0 mixing vanishes at this point.
  - The heavy nu_R3 (f3 = 0.40, m^2 = 0.755 mu^2 at x = 1) is included in V1 but massless in V2's matching mode. The
    referee estimates < 1e-4 in lambda.
- At x = 0.5 the couplings are the full theory's MS-bar couplings run below m_R (run_below), the consistent choice:
  decoupling happens through the matching. The cost there is larger heavy logs (ln M^2/mu^2 about 1.6-3.3 for the heavy
  vectors), and (b) is a two-octave extrapolation of beta2.
- Taken as given: the record's boundary, fits, Majorana setting, GW convention and engine, and GL-JN4's limits (no
  bounce, the degenerate {D5, mirror} pair, one-loop running of everything else). The neutrino side is not re-fitted.
- x = 4's no-vacuum is not chased beyond the scan (s/s1 in [0.30, 1.40]); it is a reading, not a label input.

## 8. What it means for the record

- **The benchmark passes the direct matching and stays inside the window at two loops over x = 0.5-2.**
  - At m_R the record's formula with dK1 agrees with the direct one-loop matching to 0.0006 in lambda (0.19 GeV) at
    both points.
  - Over the record's own scale range, two loops give M_h 123.2-125.2 GeV at both points and under both treatments, and
    122.8-125.2 GeV over all three extractions.
- **Two loops are what keep it there.** The direct one-loop matching drifts by 4.2 GeV over the same range, and K1
  leaves the window at x = 0.5 by 0.2 GeV. The record's own B(mu') row drifts by 4.9 GeV. Two loops cut the lambda spread
  by a factor 2-4.
- **It is a fixed-order statement, good at m_R, marginal at 2 m_R and failing at 4 m_R.**
  - V2 against |V0 + V1| is 2e-5 at m_R, 0.53 at 2 m_R and 1.50 at 4 m_R, where the vacuum is gone. B1's points lost
    theirs at the same ratio to the matching scale, so computation CB's three-scale control fails here as it did there.
  - The residual scale dependence (1.2-1.8 GeV) is the size of the margin to the window's lower edge at 2 m_R.
  - Settling the benchmark's light Higgs beyond 2 m_R needs a treatment of the GW scalon sector beyond fixed order, as
    computation CB concluded for B1.
- **Where the benchmark differs from B1's points.**
  - Between x = 1 and 2 its two-loop corrections are milder: spreads 0.0012 (a) and 0.0057 (b), against more than 0.02 at
    three of B1's four points under (a); the vacuum moves x0.95, against x0.78-0.89; V2/V1 at 2 mu is -0.16, against
    -0.19 to -0.25.
  - [I] K^2/B: Ranking RK gives 0.041 at the benchmark's point A, against 0.17-0.33 at B1's points. At K1 the tree K with
    B held gives 0.0412, and K_eff^2/B_eff 0.047 (referee's out_static.json).
  - [I] m_R sits where the tree D5 quartic crosses zero (a0 = -3e-4), so the vacuum is only v/m_R ~ 3 above the matching
    scale and the heavy logs there are O(1) or smaller. V2 nearly vanishes at x = 1.
- **Unchanged.** Ranking RK's ledger for the benchmark:
  - 11-13 added items;
  - two levers set with M_h in view: E through b84/b86, and the choice of neutrino fit (f3 ~ 0.40);
  - the vacuum caveats: the tuned doublet point 2.3 times deeper than D5, no bounce, the degenerate D5/mirror pair.
- BV adds no input and removes none. The papers (BIG, SHORT, S-series) are not edited.

## 9. Record lines applied (after the referee)

- Dated riders:
  - `../higgs_mechanism_ranking_2026-11-22/NOTE.md`;
  - `../gl_mechanisms_2026-11-06/NOTE.md`;
  - `../premise_inventory_2026-11-16/NOTE.md` (Rider 8).
- Memory.
- Nothing else is edited.

## Rider, 23 Nov 2026 (check RI; appended, the lines above are unchanged)

- The follow-up with the couplings run with the field: `../rg_improved_matching_ri_2026-11-23/` (refereed once, MAJOR
  REVISION of its reading; `DISPOSITIONS_RI.txt` takes precedence), RI-HOLDS.
  - Two loops, with the light direction at the vacuum's scale: 125.32, 125.79, 124.70 GeV at k = 1/2, 1, 2 (mu at the
    vacuum 0.40, 0.81, 1.70 m_R). The spread is 1.09 GeV, against 1.17 here under (a). Treatment (b)'s two-loop running
    is not in RI.
  - At k = 4 there is no one-loop vacuum inside the couplings' range, and two loops give 113.1 GeV (here: no vacuum at
    4 m_R).
  - The scalon stiffness with the fields run is 0.00815 / 0.00817 at k = 1, against 0.00796 / 0.00804 here at m_R.
- So RI does not answer the thin margin under (b).

## Rider 2, 23 Nov 2026 (check VC; appended, the lines above are unchanged)

- `../vacuum_caveats_vc_2026-11-23/` (refereed once; `DISPOSITIONS_VC.txt` F6 takes precedence) finds that the light
  direction used here is not the one-loop light doublet.
  - At BV's (s0, m_t^2) the lowest doublet multiplet on the 18-field subspace sits at -1.5e-3 m_R^2 (at m_R). It is
    rotated 0.05 rad from r, and 0.17 rad at 2 m_R. BV's plane coefficients themselves are reproduced exactly.
  - With the light doublet tuned exactly massless, the near-D5 quartic is -0.01786, -0.00979 and -0.00127 at
    x = 0.5, 1, 2. This note's two_field_b is -0.01803, -0.01059 and -0.00589: shifts of +0.0002, +0.0008 and +0.0046.
  - With the record's slope (314 GeV per unit lambda), the one-loop M_h (122.00, 124.56, 126.16 GeV) would move by
    about +0.05, +0.25 and +1.4 GeV (ESTIMATE).
    - The one-loop spread widens from 4.2 to about 5.6 GeV.
    - The 2 m_R value becomes about 127.6 GeV.
  - The two-loop values were not re-derived. The shift is positive and largest at 2 m_R, where the lowest two-loop
    value (123.23 GeV) sits. If it carried over it would raise that value; this is not computed.
- Needed: the matching re-run along the one-loop light direction, with the tuning on it.
- The vacuum caveats listed in s.8 under "Unchanged" are now computed in VC:
  - tunnelling is negligible;
  - there are no walls after inflation;
  - there is a new inflation condition.

## Rider 3, 23 Nov 2026 (check LD; appended, the lines above are unchanged)

- The re-run along the one-loop light direction is done: `../light_direction_ld_2026-11-23/` (refereed once, MINOR
  REVISION of its reading; `DISPOSITIONS_LD.txt` takes precedence). Frozen label LD-HOLDS (this note's rules along the
  one-loop direction).
- This note's procedure is used unchanged, except for the plane direction (0.057, 0.052, 0.171 rad from rdir at 0.5, 1,
  2 m_R) and dl_mf along it. M_h in GeV:
  - one loop: 122.06, 124.82, 127.53 (here 122.00, 124.56, 126.16);
  - two loops (a): 123.79, 125.17, 126.28 (here 123.75, 124.92, 124.67);
  - treatment (b): 125.10, 125.17, 124.83 (here 124.98, 124.92, 123.23).
- Under (b) the spread is 0.34 GeV for the primary extraction (here 1.75). It is about 0.45-0.97 GeV under this note's
  other two extractions, against 1.47-2.45 here (ESTIMATE). The margin at 2 m_R becomes 2.6 GeV (here 1.03).
- Under (a) and at one loop the spreads grow, to 2.5 and 5.5 GeV. (a)'s spread is the two-loop running it omits.
- At 4 m_R (one loop, LD's referee): 130.04 GeV along the one-loop direction. This note's 127.30 GeV there was computed
  along a direction whose light multiplet is tachyonic by 0.095 m_R^2, and is superseded.
- Read this note's tables with these values where the light direction matters. The label (BV-HOLDS) and the costs are
  unchanged.
