# Check VC: the benchmark's vacuum caveats (23 Nov 2026)

**Status: VC-T-SAFE (tunnelling) and VC-H-VIOLATED (history).** These are the frozen labels of PROTOCOL_VC s.2.5 and
s.3.5.
- Refereed once (`working/referee_vc/REFEREE_VC.txt`): MAJOR REVISION of the reading, both labels confirmed.
- `DISPOSITIONS_VC.txt` takes precedence; this note is revised to it.
- Deviations D1-D6 are in DEVIATIONS_VC.txt, with dated corrections.

**In short.**
- **The caveats.**
  - (C1) After the tuning a doublet point lies deeper than D5 (2.30 times, a tree estimate), and no bounce had been
    computed.
  - (C2) D5 and its mirror are degenerate, so domain walls form unless one is selected early.
- **The deeper vacuum exists, and is deeper than recorded.**
  - Setting: the 18-field subspace X (D5, its mirror, the 16 doublet components), at one loop, with the light Higgs tuned
    exactly massless.
  - The deepest point is a pure-Phi doublet point with the D5 field off. It is 3.8 times D5's depth at m_R in the
    record's convention, 3.5 times with all states, and 2.4-5.0 times over 0.5-2 m_R.
  - The record's 2.30 was the tree value along the light direction.
  - The point is a one-loop minimum on X. Off X it is stationary and convex at tree level, and convex at one loop along
    the softest directions (referee).
- **Tunnelling into it is negligible: VC-T-SAFE.**
  - The bounce action is at least 1,473 at every scale and in both conventions. Survival needs 4 ln(tau_U m_R) = 511.
  - At m_R, in the record's convention, it lies between 2,430 and 2,776. The upper end is the referee's; the check's own
    3,244 was loose.
  - The lower limit is a bound under three conditions: configurations that stay on X; the one-loop potential at fixed
    couplings; and the most negative effective quartic on all of X (-0.0108 at m_R). Off X it is supported, not proved.
- **During inflation the light Higgs is tachyonic, and K1's recorded history is hit: VC-H-VIOLATED.**
  - The record gives every scalar the conformal coupling xi = 1/6. It took this to give the Higgs +2H^2 during inflation
    (TC l.117).
  - At the benchmark the same coupling pushes the D5 vev down. The light Higgs is tuned against the D5 portal, so it is
    de-tuned by more than its own conformal mass: m^2 = -0.44 H^2 at any H, since K/2B = 1.22.
  - That is safe only if H_inf is below about 1e9 GeV, roughly a tenth of the SM instability scale (ESTIMATE).
  - K1's recorded history fixes the inflaton mass at 1.35e10 GeV, through its leptogenesis fit. For the record's
    declared plateau or quadratic inflatons that means H_inf >= 6.7e9 GeV, about 7 times too high (referee).
  - So K1's history needs either a small-field (hilltop-type) inflaton, outside the declared class, or curvature
    couplings other than 1/6.
- **The mirror: no walls after inflation, provided the field is still at D5 when inflation ends.**
  - The record already requires Pati-Salam (D5) breaking before the end of inflation (SPEC J9).
  - After inflation D5 is lost only at T = 0.335 m_R = 1.5e13 GeV, where the light Higgs turns tachyonic. K1's history
    reaches at most 1.1e12 GeV.
  - Pati-Salam breaking itself survives inflation up to H of about 1.0e13 GeV, and persists up to T of about 1.8e13 GeV
    (referee).
  - A direct D5-mirror hop during inflation, along the line between them, needs H of about 2e13 GeV. Any other route
    passes through the doublet basin, which is the light-Higgs problem itself.
- **New flag: the record's tuning direction, with an estimated effect on M_h.**
  - At one loop the light doublet is rotated from the tree direction r along which the record tunes: 0.05 rad at m_R,
    0.17 rad at 2 m_R.
  - With the record's m_t^2 the true light doublet is tachyonic off the (n, r) plane: -1.5e-3 m_R^2 at m_R.
  - Tuned correctly, the matched quartic moves by +0.0002, +0.0008 and +0.0046 at 0.5, 1 and 2 m_R. That is about
    +0.05, +0.25 and +1.4 GeV in Check BV's one-loop M_h (ESTIMATE, referee). Two loops were not re-derived.
  - The record's matching should be re-run along the one-loop light direction.
- Nothing lowers the input count.

## 1. Question and protocol

- **Why.** The author, 23 Nov: "let's do the vacuum caveats first" (option C after Scoping MD and Check RI).
  - The caveats as recorded: Ranking RK NOTE l.26-28; GLJN4_REPORT l.184-185, l.427.
  - Record survey (sub-agent, read-only): `working/RECORD_SURVEY_VC.txt`.
- **Protocol.** PROTOCOL_VC.txt, frozen 2026-11-23T13:51:53Z (prefix sha256 b78dec9e...fb95; FREEZE_WITNESS_VC.txt).
  - K1 as in Checks BV and RI; couplings at mu = x m_R (x = 0.5, 1, 2).
  - The subspace X: n (D5), n_L (its mirror) and the 16 doublet coordinates that carry m_t^2. At m_R the only direction
    sourced linearly by h^2 at D5 outside n and the doublets is n_L, to 1e-6.
  - The one-loop potential in two conventions: H, the record's heavy-only projections; F, all states.
  - Part T:
    - T1, the minima from a frozen start set;
    - T2, the lower bound S_lower = 8 pi^2 / (3 |lambda~_min|), with lambda~ = 4 (V - V_fv) / |phi - phi_fv|^4
      minimised over X;
    - T3, an upper bound from trial configurations along three paths;
    - T4, a tree-level check off X.
  - Part H:
    - H2, the thermal potential;
    - H3, inflation with the record's xi = 1/6 (V + H^2 |phi|^2), and the D5-mirror barrier;
    - H4, K1's recorded history.

## 2. What was built (working/)

- `vc_common.py`: the potential on X.
  - The quartic's Hessian bilinears are built by polarisation (171 engine calls per scale, cached).
  - It provides the CW potential in both conventions, analytic gradients and the one-loop thermal potential.
  - It also holds the joint vacuum-and-tuning (D6) and the trial-configuration code (D4).
- `vc_controls.py` (VC-C1..C5); `vc_t.py <x> <H|F>` (Part T); `vc_h.py` (Part H); `vc_score.py`.
- Diagnostics, none of which decides a label: `vc_feasibility*.py`, `vc_debug.py`, `vc_c3_diag.py`, `vc_x2_debug.py`,
  `vc_h_diag.py`.
- Hashes:
  - Each run JSON records the sha256 of its driver and of vc_common; the diagnostic stdout files do not.
  - vc_t.py and vc_h.py had results added to their header docstrings after their runs, so their current hashes differ
    from those in the JSONs (DISPOSITIONS F15 (c)). The referee's reproduction stands in.
- The referee's independent reproduction: `working/referee_vc/` (scripts, stdout, out_ref/).

## 3. Controls and deviations

| control | what | result (run 4) |
|---|---|---|
| VC-C1 | V0 on X vs the engine; V0 and V1(H) on the plane vs Check RI's FastPlane | 1.6e-15; 5.5e-14 |
| VC-C2 | analytic gradients vs differences (H, F, thermal); vector and fermion pieces | <= 2.8e-10; <= 3.1e-16 |
| VC-C3 | stationary vacuum; re-tuning moves m_t^2 <= 1e-4; light multiplet overlap with r >= 0.999 | **FAIL as written** |
| VC-C4 | V_F(mirror) = V_F(D5) | <= 2.1e-13 |
| VC-C5 | the upper-bound machinery on a pure quartic | 1.2e-7 (after the D4 fix) |

- **C3 fails.** After the joint tuning the vacuum is stationary (2e-14 to 2e-8), but two parts miss.
  - The re-tuning moves m_t^2 by +1.5e-3 (m_R), +2.2e-3 (0.5 m_R) and +1.9e-2 m_R^2 (2 m_R).
  - r's overlap with the light multiplet is 0.9984 / 0.9986 / 0.985.
  - The cause (D3) is a finding, not a bug. The one-loop mixing of r with the heaviest doublet multiplet (0.029 m_R^2
    at m_R) rotates the light doublet. Its effect on M_h is in s.9 and DISPOSITIONS F6.
- **Deviations:**
  - D1: overlap measured on the four-fold light multiplet.
  - D2: the F vacuum taken at its own stationary point.
  - D3: the finding above.
  - D4: a bug in the upper-bound integrand near the false vacuum, caught by C5 and fixed. D4's reading that the
    small-sigma residuals are noise was wrong: the fit's c2 comes from the polyline cutting corners, so S_upper is valid
    but loose (F9).
  - D5: an eigen-solver fallback.
  - D6: vacuum and tuning found together.
    - Run 1 of Part T had a non-stationary false vacuum after the re-tuning. Scored, it would not have been SAFE: a
      linear-term artifact gave S_lower(2, F) = 0.57, and there were boundary minima at x = 0.5 (F7).
    - D6 was adopted after those numbers existed. It is the right fix and does not change what the label measures.
    - Run 1 is superseded by run 2.
    - D6's stopping rule was not met at x = 0.5 (|grad| 2e-9), which is harmless.

## 4. Part T: tunnelling (run 2; out/vc_t_x*_*.json)

| x | conv | m_t^2 shift | deepest point: V/V_fv (where) | lambda~_min (at rho) | S_lower | S_upper [c] |
|---|---|---|---|---|---|---|
| 0.5 | H | +2.2e-3 | 5.01, Phi-only at s = 0 [a] | -0.0179 (0.08) | 1473 | 2362 [a] |
| 0.5 | F | +2.5e-3 | 4.56, Phi-only at s = 0 | -0.0157 (1.07) | 1680 | 3178 |
| 1 | H | +1.5e-3 | 3.79, Phi-only at s = 0 | -0.0108 (3.16) | 2430 | 3244 |
| 1 | F | +1.7e-3 | 3.53, Phi-only at s = 0 | -0.0103 (3.15) | 2546 | 3526 |
| 2 | H | +1.9e-2 | 2.59, Phi-only at s = 0 | -0.0066 (4.11) | 3971 | 16072 [b] |
| 2 | F | +1.8e-2 | 2.41, Phi-only at s = 0 | -0.0061 (4.18) | 4327 | 66638 [b] |

[a] The H mirror artifact.
- In convention H the 'mirror' start runs to s_L = 7.7 m_R with V/V_fv = 22.8 (and to s_L = 4.4 with 3.2 at x = 1).
- The heavy-only projections are built at D5, so V_H is not parity-symmetric far from it. In F the mirror equals D5 (C4).
- The physical deepest point in H is the Phi-only one listed.
- At x = 0.5, H, T3's three paths were built to the artifact point. So S_upper 2362 refers to an unphysical end point,
  though it is still a valid upper bound for V_H (F10).

[b] Loose: the trial profiles fit the long paths at x = 2 poorly. S_upper only enters the FAILS rule.

[c] All S_upper values are loose: the small-sigma fit overestimates Delta V near the false vacuum (F9). At x = 1, H the
referee's path, sampled exactly, gives 2776.

- **The deeper point.**
  - In every case it is a pure-Phi doublet configuration with D5 and its mirror off: |d| = 4.0-4.6 m_R, or 1.8-2.1e14
    GeV.
  - Near it sits a saddle about 2 % shallower, the record's "Phi_diag" kind. It has one negative direction on X, about
    -3e-3 (the referee's X-Hessian).
  - T4 at x = 1, H:
    - The deepest point is a one-loop minimum on X. At tree level it is not stationary inside X (gradient 0.29).
    - Off X (224 directions) the tree gradient is 1e-11 and the tree Hessian is positive (lowest 0.70).
    - The referee's one-loop curvatures off X are positive along the two softest tree directions (+0.57 in H, +0.52 in F)
      and along a random direction.
  - It is deeper than the record's 2.30 for two reasons: the Phi-only direction has a smaller quartic than the light
    direction r, and the soft mass m_t^2 acts on all 16 doublet coordinates.
  - The ratios here take V = 0 as reference, not the origin. With the origin as reference, as for 2.30, x = 1, F gives
    3.56 instead of 3.53.
- **The effective quartic.**
  - Near D5 along the light doublet, lambda~ is -0.0098 at m_R. Check BV's matched lambda is -0.0106; the difference is
    D3's (s.9).
  - Its most negative value lies between D5 and the doublet point, at rho of about 3 m_R (s = 1.2, |d| = 2.6, mostly
    Phi): -0.0108.
  - So the two-field structure lowers the record's SM-direction Fubini number (2636, with lambda = -0.00998) only to
    2430.
  - At 0.5 m_R the minimum sits near D5 itself: -0.0179. The referee's valley finds -0.017866 at rho 0.05, 1.1e-4 lower
    (S_lower 1473.2). Check BV's matched value there is -0.0181.
  - At 2 m_R the minimum lies far out (-0.0066).
  - The referee's valley scans (rho = 0.001-50 m_R) and new starts, at every x and in both conventions, find nothing
    materially lower. lambda~ turns positive between 6 and 20 m_R.
- **T4 at y*:**
  - It is a one-loop saddle on X (tree gradient inside X 0.38).
  - Off X the tree gradient is 5e-13 and the Hessian is positive (lowest 0.37).
  - The one-loop curvature along the softest off-X direction is +0.24 (referee).
- **Label T:** S_lower >= 638.7 everywhere (the smallest is 1473), so **VC-T-SAFE**. The decay probability over the age
  of the Universe is below e^-960.

## 5. Part H: the history (out/vc_h.json; diagnostic vc_h_diag_run1_output.txt; referee ref_vc_x1_H_output.txt)

- **After inflation.** The D5 branch survives up to **T_sp,D5 = 0.335 m_R = 1.51e13 GeV**.
  - The D5 vev itself only falls to 2.84 m_R there. What is lost is the light doublet: it turns tachyonic because the
    thermal fall of the D5 vev de-tunes it faster than its thermal mass grows.
  - At 0.335 m_R the two nearly cancel: +2.85e-2 thermal against -3.12e-2 de-tuning (referee). This is one loop without
    daisy resummation, so T_sp,D5 could move by O(10 %).
  - Above T_sp the universe would leave D5 for the doublet phase, the deeper basin: a catastrophe rather than walls
    (ARGUED, not computed).
  - The D5 vev alone keeps a minimum up to T = 0.40 m_R = 1.8e13 GeV (referee, grid 0.02 m_R).
  - The origin becomes locally stable only at 0.457 m_R, so there is no T_c between D5 and the origin.
  - The doublet branch lies far below D5 at every temperature up to 0.5 m_R.
- **K1's recorded history** (GL-NT's H3: T_RH = 5.617e8 GeV, m_phi = 1.35e10 GeV):
  - T_max <= 0.449 (T_RH^2 H_e Mbar)^(1/4) = 1.1e12 GeV, even with H_e at the record's ceiling of 4.7e13 GeV. That is
    0.073 of T_sp,D5.
  - With the lower H_e that the record's own limits give (9e11 or 7e9 GeV), T_max is 4.1e11 or 1.2e11 GeV.
  - So D5 is not lost after inflation, and with J9 there are no walls and no monopoles. This assumes the field is still
    at D5 when inflation ends (the next item).
  - The thermal-tunnelling estimate S_3/T = 628 (above 150) agrees.
- **During inflation** (xi = 1/6 for every scalar, the record's framework, TC l.116-117, l.383-385):
  - The D5 vev barely moves: ds = -4e-3 at H = 0.02 m_R.
  - The D5 vev alone keeps a minimum up to H = 0.22 m_R = 1.0e13 GeV (referee, grid 0.02). GL-I's ceiling is 0.209 m_R.
  - But the light doublet multiplet turns tachyonic at every H on the grid: m^2 = -1.1e-5, -4.4e-5, -1.8e-4, -1.1e-3 at
    H = 0.005, 0.01, 0.02, 0.05 m_R, i.e. -0.44 to -0.46 H^2.
  - That matches 2 H^2 (1 - K/2B), with K/2B = 1.221 read off the X potential at D5 (K = (1/2) d m_light^2 / d s^2,
    B = m_s^2 / 8 s^2).
  - So the D5 branch is lost at the first grid point (0.02 m_R), and by the frozen rule the label is
    **VC-H-VIOLATED**.
  - The record's TC l.117 was written on 29 Sep for an SM-like Higgs. It does not hold at K1: the portal de-tuning
    through the D5 vev outweighs the conformal mass.
- **The D5-mirror barrier.**
  - On the line s = s_L, d = 0 the minimum of V_F is Delta V_M = 0.284 m_R^4. A direct Hawking-Moss hop within 60
    e-folds therefore needs H >= H_M = 2.0e13 GeV.
  - The hyperplane s = s_L also contains the doublet point (V - V_fv = -0.79 m_R^4). So any other route passes through
    the doublet basin, which is the light-Higgs problem itself (F4).
- **Lambda_I** (SM running from lambda(m_R)): 1.4e10 GeV for the record's -0.009984, 1.0e10 for BV's one loop, 1.9e10
  for BV's two loops.
- **What would make it safe (ESTIMATE, not computed here).**
  - With m^2 = -0.44 H^2 the Higgs is driven to h of order (0.44 / lambda_SM)^(1/2) H, about 5 H, while the SM quartic
    is positive.
  - It stays inside the SM barrier, and returns to the electroweak vacuum after inflation, only if that lies well below
    Lambda_I: roughly H_inf below 0.05-0.1 Lambda_I, about 1e9 GeV. This is the SM's own bound without a curvature
    coupling.
  - K1's recorded history fixes H_inf for the record's declared inflatons (referee; DISPOSITIONS F1).
    - Its inflaton mass is 1.35e10 GeV, at the kinematic threshold of its leptogenesis producer (GLJN4_REPORT l.152).
      With BR <= 1 it can be at most about 6e11 GeV.
    - Plateau inflatons have m_phi = 2H, and quadratic minima m_phi = sqrt3 H_end (GLNT_PROTOCOL l.148-152).
    - So H_inf >= 6.7e9 GeV, about 7 times above the estimate, and h ~ 3e10 GeV > Lambda_I.
  - K1's history meets the condition only in two ways:
    - a small-field (hilltop-type) inflaton with m_phi / H of about 10-15 or more. That is outside the declared class:
      GL-NT's reading (b), and GL NOTE l.860-861 already calls for one, for another reason;
    - or curvature couplings other than xi = 1/6, which the record attributes to the spectral action itself.
  - GL-I's earlier ceiling for D5 to survive inflation (9.4e12 GeV) concerns the D5 vev, not the light Higgs.

## 6. Labels (frozen)

- Part T: S_lower >= 1.25 S_crit at every x in both conventions: **VC-T-SAFE**.
- Part H: the D5 branch is lost at the first H grid point: **VC-H-VIOLATED**. The other three violation tests pass as
  computed:
  - T_max,bound against T_sp,D5: 0.073;
  - B_HM 2430. This assumes the record's +2H^2, which fails here. Evaluated honestly, the Hawking-Moss exponent along
    the light direction is about zero, and this test would fire too (F13);
  - S_3/T 628.

## 7. Predictions (PROTOCOL_VC s.5, scored as written; confirmed by the referee)

- Q1, the controls pass (85 %): **FALSE** (C3).
- Q2a, a deeper point at s < 0.05 s0 (60 %): **TRUE**.
- Q2b, deeper than 2.30 (35 %): **TRUE** (3.79).
- Q3a, lambda~_min(1, H) in [-0.03, -0.008] (60 %): **TRUE** (-0.0108).
- Q3b, S_lower(1, H) > 1000 (75 %): **TRUE** (2430).
- Q4, label T (SAFE 85 %): **VC-T-SAFE.**
- Q5, S_upper(1, H) < 2636 (70 %): **FALSE** (3244 as computed). The referee's 2776, on an exactly sampled path, is also
  above 2636.
- Q6, T_sp,D5 in [0.1, 0.6] m_R (60 %): **TRUE** (0.335).
- Q7, H_D5 within 30 % of GL-I's 0.209 m_R (55 %): **FALSE** as frozen; the branch is lost at the first point, by the
  light doublet. Read as the D5 vev alone it would be TRUE (0.22 m_R, referee).
- Q8, label H (VIOLATED 15 %): **VC-H-VIOLATED.**
- Q9, nothing lowers the count (99 %): **TRUE.**

## 8. Limits

- The subspace X, not all 248 fields.
  - The lower bound holds for configurations that stay on X.
  - At the deepest point and at y* the tree potential is stationary and convex in every direction off X. The one-loop
    curvature is positive along the softest of them and along a random one (referee).
  - A deeper point or an easier path off X is not excluded at one loop.
- One loop, at fixed couplings over the field range (conservative below m_R; logs O(1) above). No two-loop terms and
  no RG improvement.
- Convention H is the record's matching device near D5. Far from D5 it is not parity-symmetric (note [a]), and F is the
  physical potential there. The label holds in both.
- The upper bound comes from simple trial profiles on polyline paths. Its small-sigma fit overestimates Delta V, so it
  is valid but loose (F9). The lower bound is the label's quantity.
- Thermal:
  - one loop, no daisy resummation, J at max(m^2, 0);
  - F's ten tree-level tachyons at m_R enter as massless;
  - T_sp,D5 is a near-cancellation and could move by O(10 %);
  - the thermal-tunnelling number is an estimate.
- Inflation:
  - the conformal coupling is the record's framework;
  - the safe-H estimate in s.5 is an order of magnitude, not a stochastic computation;
  - the inflaton-class reading uses the record's relations, not a model.
- D3's effect on M_h is an estimate from the valley quartic and the record's slope, at one loop. No matching was
  re-run.
- Gravity is neglected: the bounce scale is 1e-5 of the Planck mass.

## 9. What it means for the record

- **(C1) is answered.**
  - The deeper vacuum is real: a pure-Phi doublet point 2.4-5 times D5's depth, deeper than the record's 2.30.
  - But the benchmark's vacuum decays far too slowly to matter: S >= 1473, and between 2430 and 2776 at m_R. That is
    about as metastable as the Standard Model's own vacuum.
- **(C2) is answered for the history after inflation**, within the record's own requirement (J9).
  - D5 and its mirror are not re-chosen after inflation. The threshold is T = 1.5e13 GeV, and K1's history stays a
    factor 14 or more below it.
  - This holds only if the field is still at D5 when inflation ends, which is the next item.
- **New items for the record:**
  - Inflation with xi = 1/6 makes the benchmark's light Higgs tachyonic (m^2 = -0.44 H^2), through the de-tuning of the
    hierarchy tuning by the D5 vev.
    - It is safe only for H_inf below about 1e9 GeV (ESTIMATE).
    - K1's recorded history, with the record's declared inflaton class, has H_inf >= 6.7e9 GeV.
    - So that history needs a small-field (hilltop-type) inflaton outside the declared class, or curvature couplings
      other than 1/6.
    - TC l.117 does not hold at K1.
  - The record's one-loop tuning along the tree light direction leaves the true light doublet slightly tachyonic off the
    (n, r) plane.
    - The right tuning shifts m_t^2 by 0.6 % at m_R and rotates the light Higgs by 0.05 rad (0.17 rad at 2 m_R).
    - It moves the matched quartic by +0.0002, +0.0008 and +0.0046 at 0.5, 1 and 2 m_R. That is about +0.05, +0.25 and
      +1.4 GeV in Check BV's one-loop M_h, widening its spread from 4.2 to about 5.6 GeV (ESTIMATE). The size matches
      BV's margins and the BV/RI spreads.
    - The record's matching (BV, RI) needs a re-run along the one-loop light direction.
- **Nothing lowers the input count.** The inflation item restricts the declared inflaton (J9) and removes no input. The
  papers are not edited.

## 10. Record lines applied (after the referee)

- `DISPOSITIONS_VC.txt` (new); dated corrections appended to `DEVIATIONS_VC.txt`.
- Dated riders:
  - `../gl_mechanisms_2026-11-06/NOTE.md`;
  - `../higgs_mechanism_ranking_2026-11-22/NOTE.md` (Rider 4);
  - `../premise_inventory_2026-11-16/NOTE.md` (Rider 11);
  - `../benchmark_check_bv_2026-11-22/NOTE.md` (Rider 2);
  - `../rg_improved_matching_ri_2026-11-23/NOTE.md`;
  - `../topology_cosmology_2026-09-29/SCOPING.md` (on TC l.117).
- Memory.
- Nothing else is edited.

## Rider, 23 Nov 2026 (check LD; appended, the lines above are unchanged)

- The flag of s.9 (the tuning direction; DISPOSITIONS_VC F6) is now computed: `../light_direction_ld_2026-11-23/`
  (refereed once; `DISPOSITIONS_LD.txt` takes precedence). Frozen labels: LD-HOLDS and LD-RI-HOLDS.
- Matched along the one-loop light direction, the benchmark's M_h moves by -0.02 to +0.25 GeV at and below m_R, and by
  +1.4 to +1.6 GeV at 2 m_R, as estimated here. At m_R the one-loop quartic is -0.0097888, this note's valley value.
- Every label value stays in the window:
  - under Check BV's treatment (b): 125.10, 125.17 and 124.83 GeV at 0.5, 1, 2 m_R;
  - RG-improved: 125.30, 125.89 and 126.18 GeV.
- What runs across scales is the tree direction. The one-loop direction is about three times more stable, and the two
  cross near 0.7 m_R.

## Rider 2, 24 Nov 2026 (check IH; appended, the lines above are unchanged)

- Part H's ESTIMATE (s.5, "What would make it safe") is replaced by a computation: `../inflation_higgs_ih_2026-11-24/`
  (refereed once, MAJOR REVISION of its reading; `DISPOSITIONS_IH.txt` takes precedence). Frozen label: IH-MARGINAL.
- With the one-loop curved-space SM potential, RG-improved, and xi_eff = -0.042 at m_R (the tree response with the
  record's two-loop K and B, plus a curvature threshold), the light Higgs survives the last 60 e-folds only for
  H <= 3.15e9 GeV at central inputs. That is 2.1 times below K1's H_K1 = 6.75e9 GeV; at H_K1 it has no inflationary
  minimum.
- At this note's own inputs (M_h 124.56-124.92 GeV) the computed bound is 1.1-2.1e9 GeV (0.10-0.11 Lambda_I), as
  estimated here. Check LD's re-matching (M_h 125.17 GeV) raised it.
- The margin is the Higgs quartic at 1e10-1e11 GeV. With the measured M_h, K1's history holds for M_t <= 172.36 GeV
  (0.7 sigma low) or alpha_s >= 0.1186. With K1's own matched quartic it needs a matched M_h >= 125.57 GeV.
- The rescues of DISPOSITIONS_VC F1 are cheaper than estimated: a small-field inflaton with m_phi / H >= 4.3 (not
  10-15), or curvature couplings about 20 % from 1/6 (doublets 0.206, or D5 0.134).
- VC-H-VIOLATED stands at central inputs. Nothing lowers the count.

## Rider 3, 24 Nov 2026 (check IH-R; appended, the lines above are unchanged)

- At the record's RG-improved matching: `../inflation_ri_ihr_2026-11-24/` (refereed once; `DISPOSITIONS_IHR.txt` takes
  precedence). Frozen label: IHR-MARGINAL. K1's history survives at k = 1 and 2 (M_h 125.89 and 126.18 GeV) and fails at
  k = 1/2 (125.30 GeV).
- Every verdict turns on the matched M_h against about 125.6 GeV, by margins below the matching's own uncertainty. With
  the measured M_h it fails at every k. So whether this note's history condition holds is undecided at the record's
  precision.
