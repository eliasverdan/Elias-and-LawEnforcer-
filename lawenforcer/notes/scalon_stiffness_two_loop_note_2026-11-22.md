# Computation CB: the scalon stiffness B and the light-Higgs quartic at two loops (22 Nov 2026)

**Status: B-UNCONTROLLED** (frozen label, PROTOCOL_CB s.2). Refereed: REFEREE_CB.txt, MAJOR REVISION. Revised here;
DISPOSITIONS_CB.txt takes precedence.

**In short.**
- Audit HA found the record's one-loop light-Higgs verdict at B1 not established. The light quartic moves by 0.12-0.15
  over mu in [mu_m, 4 mu_m], because the scalon stiffness B grows x1.7-2.0.
- CB adds the full two-loop effective potential (S.P. Martin's general formulas) and asks whether the scale dependence
  settles.
- Between mu_m and 2 mu_m it partly does. The vacuum v moves only x0.98-1.03, against x1.18-1.27 at one loop. The
  light-quartic spread falls at three of the four points.
- But B overshoots. It rises with mu at one loop (+31 to +46 % in the scalon mass) and falls at two loops (-8 to -25 %).
- The two-loop term grows fast with the scale: 4-9 % of V1 at mu_m, 19-25 % at 2 mu_m and 34-41 % at 4 mu_m. At 4 mu_m
  the D5 vacuum is gone at all four points, with or without treatment (b).
- So fixed-order perturbation theory does not control B over the protocol's scale range. The label also fails without
  4 mu_m: on mu_m and 2 mu_m alone the spread exceeds 0.02 at points 0 and 3.
- The light-Higgs verdict at B1 stays **OPEN**.
- Every two-loop lambda computed (both treatments, both scales with a vacuum) lies 0.10-0.29 below the window.

## 1. Question and protocol

- PROTOCOL_CB.txt (frozen 22 Nov 10:33:11Z; FREEZE_WITNESS_CB.txt). Deviations in DEVIATIONS_CB.txt:
  - D1: formula (b) is primary;
  - D2: treatment (b) uses the full V at tachyon-free points;
  - D3: matching mode;
  - D4: post-result changes, written at the referee's request.
- Points are audit HA's four with a stable light state:
  - 0: HSM t0, tan b 0.2, +;
  - 1: HSM t0, tan b 0.8, -;
  - 3: HSM t0*, tan b 0.8, -;
  - 5: GL-HS B1_w1, tan b 0.5, +, at '1e-05H_sc'.
- Scales: {mu_m, 2 mu_m, 4 mu_m}. V = V0 + V1 (heavy-only) + V2 (Martin, hep-ph/0111209, every term), in Landau gauge,
  MS-bar.
- Light quartic by formula (b): lambda^(2) = 4 [Lam_eff - K_eff^2/(4 B_eff)] + dl_mf, at the two-loop vacuum and tuning.
- Treatment (a): the record's one-loop running.
- Treatment (b): (a) plus the two-loop running of V0's plane coefficients. These are extracted at mu_m from the RG
  relation (cb_beta2 stage 1). V0 is shifted by (a, b, c) ln(mu/mu_m), and the vacuum, tuning and formula (b) are redone
  (cb_btreat.py; D4 (i)).

## 2. What was built (working/)

- **Loop functions** (twoloop_funcs.py): Martin's (2.17)-(2.28) and (4.12)-(4.29).
  - Precision fixes: cancellation-free A and B in I, and a series Li2; limit formulas below a mass ratio of 1e-8; a
    first-order additive form for two small vector masses below 3e-5.
  - The f_VVS line of App. B in MARTIN_FORMULAS.txt read 9x^2/2 + 9y^2/2. Dimensions and numerics give 9x/2 + 9y/2.
- **Couplings** (cb_couplings.py): the scalar cubic tensor and quartic contractions from the record's Basis, the
  structure constants, and the Takagi factorisation.
- **Potential** (cb_lib.py): V2g sums every term over mass levels (degenerate multiplets). It equals the per-state V2
  to 1.2e-12 (old mode) and 7e-14 (D3 mode).
  - A 1e10-operation einsum was replaced by tensordots, and squared couplings below 1e-24 of the largest are treated as
    zeros. Both are exact to rounding.
- **Matching mode (D3).** Light lines are massless in V2: UL (D5 Goldstones, n, r, T_u r), ULv (the SM vectors) and all
  fermions. Heavy states diagonalise the projected heavy blocks, the record's V1 subspaces.
  - The light set is fixed by symmetry, not by mass. At mu_m the light Goldstones, r's partners and the scalon have
    m^2/s0^2 = 0.024, 0.029-0.036 and 0.072; the heavy partner doublets sit at 0.035-0.044.
  - D3 rests on loop counting: light tree masses at the loop vacuum are O(one loop).
  - The light-heavy mixing is O(one loop) at h = 0. Along h it is tree-level (2 s h Hx), but small: the dropped piece
    is < 2e-4 in lambda (REFEREE_CB R4).
  - Run 1 used overlap-based light flags in the full eigenbasis, and failed: r is not a tree eigenstate at the tuned
    vacuum, so the flags flipped with h and V2 jumped by 3e-5.
- **Main run** (cb_run.py; points 1, 3, 5 from run 3, point 0 from run 4):
  - one loop exactly as audit HA;
  - at two loops, a coarse scan of V(s, 0) over s/s1 in [0.30, 1.40], cubic refinement, and joint vacuum + tuning
    iteration, with a re-scan if the vacuum is lost under the tuning;
  - formula (b) by audit HA's stencils;
  - the tuning converges to |d2V/dh2| < 1e-10 s0^2.

## 3. Controls (all pass)

| control | what | result |
|---|---|---|
| V1 | loop functions: special cases, App. B Q-derivatives, limits, I vs an 80-digit re-implementation | I to 1.2e-15; derivatives <= 2.4e-12; limits 1e-16. The referee's R1 adds a test of I independent of the closed form (mixed derivatives against 4-d integrals): 2.1e-13 |
| V2 | O(N) toy, two-loop RG relation (SSS, SS and the scalar assembly; the toy builds its own couplings) | 2e-10 of mu dV2 (tolerance 1e-6) |
| V3 | full model, (mu d_mu)^2 V2 = beta1.d_c - gamma1 phi.d_phi of STr M^4/32 pi^2, two plane points | 9.9e-12 and 1.05e-11 (tolerance 1e-4); every term type contributes |
| V4 | audit HA's one-loop numbers with V2 off | 2.2e-7 at points 1, 3, 5; 1.35e-7 at point 0 against the audit's own code (cb_v4_point0.py) |
| V2g | level sums = per-state V2 | 1.2e-12, 7e-14 |
| D1 | two-loop valley vs formula (b), point 1 | 1.5e-7 at mu_m; 1e-6 at 2 mu_m, where the vacuum sits 22 % lower (tolerance 0.003) |
| (b) fit | R from the RG relation is an exact quartic at tachyon-free points | residual 4e-11, 3e-11, 1e-8, 6e-9 (points 0, 1, 3, 5) |

- The (b) fit tests single logs at 1e-6 to 1e-3 per term type, except FFbarS (REFEREE_CB F10). Its stated expectation
  on the odd coefficient a3 (< 1e-8 of a) failed at all points (a3/a up to 3e-4). That is fit noise: an even-only refit
  moves the (b) shift by < 1e-6 (referee's R3b).
- The RG-based controls are blind to V2's Q-independent parts. Those rest on the transcription, on the consistency of
  the general and limit formulas (1e-16), and for I on R1.
- After D3, V2 is smooth (cb_hprofile run 2): (V2(h) - V2(0))/h^2 = -1.5961e-3 from h = 5e-4 s0 up, drifting as h^2.
  The light count is 14 at every h.

## 4. Results (cb_labels_output.txt, cb_physical_output.txt; out/cb_k.json, out/cb_btreat_k.json)

V2/V1 is measured at the one-loop vacuum. The vacuum ratio is the two-loop vacuum over the one-loop one. B is B_eff;
the percentage is the change from one to two loops.

| point | mu | lambda 1-loop | B 1-loop | B 2-loop (a) | V2/V1 | vacuum ratio | lambda^(2) (a) | lambda^(2) (b) |
|---|---|---|---|---|---|---|---|---|
| 0 | mu_m | -0.179 | 0.00876 | 0.00737 (-15.9 %) | -0.09 | 1.003 | -0.202 | -0.202 |
| 0 | 2 mu_m | -0.117 | 0.01145 | 0.00434 (-62 %) | -0.25 | 0.776 | -0.267 | -0.312 |
| 0 | 4 mu_m | -0.063 | 0.01771 | no vacuum | -0.41 | - | - | - |
| 1 | mu_m | -0.129 | 0.00886 | 0.00754 (-14.9 %) | -0.09 | 1.004 | -0.145 | -0.145 |
| 1 | 2 mu_m | -0.046 | 0.01164 | 0.00469 (-60 %) | -0.25 | 0.783 | -0.116 | -0.141 |
| 1 | 4 mu_m | +0.007 | 0.01802 | no vacuum | -0.40 | - | - | - |
| 3 | mu_m | -0.174 | 0.00767 | 0.00714 (-7.0 %) | -0.05 | 1.016 | -0.181 | -0.181 |
| 3 | 2 mu_m | -0.082 | 0.00945 | 0.00569 (-40 %) | -0.19 | 0.886 | -0.131 | -0.147 |
| 3 | 4 mu_m | -0.023 | 0.01296 | no vacuum | -0.34 | - | - | - |
| 5 | mu_m | -0.191 | 0.00830 | 0.00777 (-6.4 %) | -0.04 | 1.020 | -0.197 | -0.197 |
| 5 | 2 mu_m | -0.119 | 0.01052 | 0.00604 (-43 %) | -0.20 | 0.889 | -0.188 | -0.210 |
| 5 | 4 mu_m | -0.060 | 0.01529 | no vacuum | -0.36 | - | - | - |

- **Scale stability from mu_m to 2 mu_m** (cb_physical.py; matches the referee's R6). Reading: one loop | two loops (a) |
  (b) in full.
  - The vacuum v in GeV: x1.18-1.27 | x0.98-1.03 | x0.94-1.01.
  - The scalon mass sqrt(8 B_eff) v: x1.31-1.46 | x0.75-0.92 | x0.69-0.90.
  - The lambda spreads: 0.062, 0.083, 0.091, 0.072 | 0.066, 0.029, 0.050, 0.008 | 0.111, 0.003, 0.034, 0.013 (points 0,
    1, 3, 5). Two loops improve the spread at points 1, 3 and 5, and worsen it at point 0.
- **Treatment (b) done in full** (D4 (i)). At 2 mu_m it shifts lambda by -0.045, -0.026, -0.016, -0.021.
  - The vacuum moves x0.96-0.99, and B_eff falls slightly (-2 % to -8 %), as the GW argument says.
  - The first version (a linearisation at a fixed vacuum) gave -0.0004 to -0.011 and is superseded.
  - It reproduces the referee's independent R5 to 1e-5.
- **No vacuum at 4 mu_m.** It holds under (a) and under (b). V2 exceeds |V0 + V1| for s/s1 from 0.3 to 1.3 at every
  point, and V(s, 0) rises monotonically there. At point 1 it rises from s/s1 = 0.02 (cb_vprofile_1_4_small_run3).
  - With the one-loop m_t^2, heavy scalars are tachyonic below s/s1 ~ 0.4 (point 1) and 0.5-0.6 (points 0, 3, 5), so
    part of the scan saw clipped masses.
  - The referee's R2 (point 1) closes that gap. V rises over s/s1 = 0.5-2.5. With m_t^2 retuned along the candidate
    vacua (family kappa m_t2_1 f^2, kappa = 0.7-1.3), dV/ds > 0 for f = 0.3-1.3, and no heavy scalar is tachyonic. Without
    D3 (full-mode V2), the slope is 10-12 % steeper.
  - So the result is not an artefact of the scan range, the fixed m_t^2, the clipping or D3.
  - The two-loop running of the s^4 coefficient is positive at every point: 5.2e-4, 5.2e-4, 1.9e-4 and 3.7e-4 per
    e-fold at points 0, 1, 3, 5. Treatment (b) therefore pushes V further from a vacuum at 4 mu_m.
  - Reading (REFEREE_CB F3). At 4 mu_m the tree D5 quartic is 0.037 (2.1 B), so the logs at the vacuum are about -2.6.
    V2's double-log term then removes the stationary point. This is a statement about fixed order, not about the model.

## 5. Labels (frozen, PROTOCOL_CB s.2)

- B-CONTROLLED needs both of these:
  - the spread under (b) <= 0.02 at every point over the three scales: FAILS, since there is no two-loop vacuum at
    4 mu_m (rule D4 (iv));
  - |V2's shift of B at mu_m| <= 50 %: holds (6-16 %).
- The failure does not need the 4 mu_m rule. On mu_m and 2 mu_m alone the spread under (b) exceeds 0.02 at points 0
  (0.111) and 3 (0.034); under (a) at points 0, 1 and 3.
- **B-UNCONTROLLED**: perturbation theory does not settle B at these points. No light-Higgs verdict is issued.
- For information only: at mu_m all four lambda^(2) (-0.145 to -0.202) lie below the vacuum threshold, -0.1219.

## 6. Predictions (PROTOCOL_CB s.3, scored as written)

- Q1, validations pass after debugging (80 %): **TRUE**. All controls pass; V4 at point 0 needed the audit's own code.
- Q2, V2 raises B at mu_m by +5 % to +40 % (55 %): **FALSE**. V2 lowers B, by 6-16 %.
- Q3, under (b) the spread falls to 0.02-0.06 (50 %): **FALSE**, the stricter reading (REFEREE_CB F9).
  - No three-scale spread exists, because there is no vacuum at 4 mu_m. The predicted controlled improvement did not
    occur. The two-scale spreads under (b) are 0.003-0.111.
  - The label branch is B-UNCONTROLLED, the favoured side (65 %).
- Q4, lambda^(2) at mu_m in [-0.18, -0.08] (70 %): **FALSE**. Only 1 of 4 is inside (-0.145). The values lie lower
  than predicted (-0.181, -0.197, -0.202). "FAILS if controlled" does not apply.
- Q5, nothing lowers the input count (95 %): **TRUE**.

## 7. Limits

- Fixed order: two-loop V with one-loop running, plus (b)'s two-loop running of V0's plane coefficients. No
  resummation of V2's logarithms, and no three-loop term.
- V2 is at leading hard-region order (D3). The dropped light-heavy mixing is < 2e-4 in lambda at one loop.
- The E term enters V2's masses but not its cubic and quartic couplings. The couplings come from the record's basis
  Hessians, as the protocol states. Expected effect below about 1 % of V2 (REFEREE_CB F7).
- gamma2 is absorbed in (b) (s.1.6): about 10 % of the (b) correction.
- Taken as given: the boundary Lambda_b, the EXT GW convention, the record's couplings and E, and the declared m_t^2
  (not run).
- Not addressed: the partner doublets and the missing nu_R Yukawa below m_R (audit HA M5, S11).
- V3 ran at one point's couplings, at two plane points.

## 8. What it means for the record

- **Audit HA's conclusion stands, and is sharpened.** The one-loop B1 light-Higgs verdict ("EMPTY") is not established,
  and two loops do not establish it either.
  - Two loops stabilise the vacuum between mu_m and 2 mu_m, and at three points lambda too.
  - They overshoot in B.
  - They lose the vacuum at 4 mu_m, where V2 is 34-41 % of V1.
  - The GW scalon sector of this content (248 real scalars) is not controlled by fixed-order perturbation theory over
    [mu_m, 4 mu_m].
- **What the numbers say where they exist.**
  - All computed two-loop lambdas lie 0.10-0.29 below the window [-0.0179, +0.0015]. The closest is -0.116 (point 1,
    2 mu_m, (a)). Under (b) every value is at or below -0.141.
  - Two loops move lambda at mu_m, where the logs are smallest, away from the window, by -0.006 to -0.023.
  - At one loop, point 1 crosses the window between 2 mu_m and 4 mu_m (audit HA M4: 111.7 -> 129.9 GeV). It ends at
    +0.0066, above it. At two loops there is no vacuum at 4 mu_m, so that crossing has no counterpart.
- **Status:** OPEN. It is not EMPTY by theorem, and nothing computed approaches the window. Settling it needs a
  treatment of the scalon sector beyond fixed order, for example RG improvement with a field-dependent scale, or
  higher orders.
- Nothing here lowers the input count.

## 9. Record lines applied (after the referee)

- Dated riders:
  - `../higgs_matching_audit_2026-11-22/NOTE.md`;
  - `../gl_mechanisms_2026-11-06/NOTE.md`;
  - `../higgs_meeting_point_2026-11-21/NOTE.md`;
  - `../higgs_premise_screen_2026-11-21/NOTE.md` (Rider 3);
  - `../higgs_creative_round_2026-11-22/NOTE.md`;
  - `../premise_inventory_2026-11-16/NOTE.md` (Rider 6).
- Memory.
- The papers (BIG, SHORT, S-series) are not edited.
