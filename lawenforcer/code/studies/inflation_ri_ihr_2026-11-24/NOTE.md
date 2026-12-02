# Check IH-R: the light Higgs during inflation at the RG-improved matching (24 Nov 2026)

**Status: IHR-MARGINAL (the frozen label of PROTOCOL_IHR s.4).**
- Refereed once (working/referee_ihr/REFEREE_IHR.txt): MAJOR REVISION of the reading. The label, the controls, the
  numbers and the prediction scores stand. **DISPOSITIONS_IHR.txt takes precedence over this note.**
- Protocol frozen 2026-11-24T10:33:30Z (FREEZE_WITNESS_IHR.txt). No deviations were needed.

## In short

- **The question.** Check IH found that K1's recorded history fails at the record's fixed-order two-loop matching: the
  light Higgs survives inflation only for H <= 3.15e9 GeV, against H_K1 = 6.75e9 GeV. Its referee (F1) found that the
  outcome is set by the Higgs quartic at 1e10-1e11 GeV, i.e. by the matched M_h. This check repeats Check IH at the
  record's RG-improved matching (Check RI's aligned procedure along the one-loop light direction, Check LD), which gives
  higher M_h values, with that matching's own curvature coupling.
- **The result, IHR-MARGINAL.** With the RG-improved matched quartic, K1's history survives at k = 1 and 2 and fails at
  k = 1/2:

| k | M_h (GeV) | xi_eff (frozen) | H_max (GeV) | H_max / H_K1 | M_h - M_h,req (GeV) |
|---|---|---|---|---|---|
| 1/2 | 125.30 | -0.059 | 3.43e9 | 0.51: fails | -0.35 |
| 1 | 125.89 | -0.049 | 1.22e10 | 1.81: passes | +0.28 |
| 2 | 126.18 | -0.059 | 2.20e10 | 3.26: passes | +0.54 |

- **The check does not decide whether K1's history survives** (DISPOSITIONS_IHR F1).
  - Each verdict rests on the matched M_h against M_h,req = 125.6 GeV, by margins of +0.28, +0.54 and -0.35 GeV.
  - These margins are smaller than the matching's own uncertainty. Its k-spread (0.88 GeV) is a lower bound on it, and
    the two-loop running it omits moved the fixed-order values by 1.3-1.45 GeV over 0.5-2 m_R.
  - So the RG-improved matching straddles the requirement, while treatment (b) lies below it.
- **With the measured M_h it fails at every k.** At 125.20 GeV, with central M_t and alpha_s, K1's history fails at
  every k (0.42-0.51 H_K1), as in Check IH. There it needs M_t <= 172.37 GeV.
- **At k = 1** the pass survives every SM-input, scale and threshold reading (1.50-2.17 H_K1), but not a matched M_h
  0.28 GeV lower.
- **The light Higgs is tachyonic at every point.** As frozen, xi_eff is -0.059, -0.049 and -0.059. With the RG-improved
  potential's field-dependent scale in the curvature part, and the threshold at the RG-improved vacuum, it is about
  -0.043, -0.039 and -0.049 (ESTIMATE; F2, F3). That raises H_max by 9-15 % and changes no verdict.
- Nothing lowers the input count.

## 1. Question and protocol

- PROTOCOL_IHR s.1: at the record's RG-improved matching (k = 1/2, 1, 2), with that matching's own xi_eff and quartic,
  does K1's light Higgs survive inflation at H_K1 = 6.747e9 GeV?
- Method (s.2): Check IH's code, imported read-only, at Check RI's points.
  - The matching comes from Check LD's out/ld_ri_k<k>.json, block 'F': mu_m = m_R e^tau, lambda(mu_m), K and B.
  - delta_thr comes from Check IH's Part A at x_k = e^tau_vac (Check RI's stored two-loop scale, where the Hessian
    bilinears are cached), at X's one-loop joint vacuum and tuning there.
  - The SM side is as in Check IH, with K1's own quartic (way (i)) at central M_t and alpha_s.
- Label (s.4), following Check RI's rule structure:
  - IHR-HOLDS if H_max >= H_K1 at k = 1/2, 1 and 2;
  - IHR-MARGINAL if k = 1 passes and k = 1/2 or 2 fails;
  - IHR-FAILS if k = 1 fails.

## 2. What was built (working/)

- ihr_common.py: the protocol assert, the constants, and the readers of Check LD's RI inputs.
- ihr_xi.py: Part A at the three points (ihr_xi_run1_output.txt, out/ihr_xi.json; 574 s).
- ihr_sm.py: the SM side, the controls IHR-C1 and C2, and the readings (ihr_sm_run1_output.txt, out/ihr_sm.json;
  184 s).
- ihr_score.py: ihr_score_run1_output.txt, out/ihr_score.json.
- Expected outcomes were written into the drivers' headers before their first runs. ihr_sm.py's was written before
  Part A had printed anything (referee F4). All 52 recorded provenance hashes match the files.
- M_h,req uses brentq where the protocol says bisection (as DISPOSITIONS_IH F8 (b)); immaterial.

## 3. Controls

| control | result |
|---|---|
| IHR-C1 (Check IH reproduced) | H_max 3.1478848e9 GeV, identical to Check IH's central value, by construction (Check IH's function on Check IH's inputs): PASS |
| IHR-C2 (the matching read right) | the profiles reproduce Check LD's M_h (125.2989, 125.8865 and 126.1833 GeV) exactly, and K/2B equals F's to 15 digits: PASS |
| IHR-C3 (Part A at RI's points) | the alignment converged at every point, in round 4, the last allowed. The light level is four-fold. xi_dir against X's own formula: +2.3e-6, +1.2e-7 and +5.0e-8 (tolerances 7.4e-5, 4.6e-5, 2.0e-5): PASS |

## 4. Part A: the curvature coupling at RI's points (out/ihr_xi.json)

| k | x_k | X's K/2B (one loop) | delta_thr | K/2B (Check LD, F) | (1/6)(1 - K/2B) | xi_eff |
|---|---|---|---|---|---|---|
| 1/2 | 0.4023 | 1.4447 | -0.0261 | 1.1984 | -0.0331 | **-0.0592** |
| 1 | 0.8149 | 1.2751 | -0.0119 | 1.2240 | -0.0373 | **-0.0492** |
| 2 | 1.6988 | 1.0725 | -0.0029 | 1.3359 | -0.0560 | **-0.0589** |

- The referee reproduced delta_thr with the full shifted-mass potential at finite R: -0.0260972, -0.0118732, -0.0028979.
- Where the threshold is evaluated (F3). It sits at X's one-loop vacuum at x_k, not at the RG-improved vacuum (s0 = 3.33
  against 2.97 at k = 1/2). Its response uses that vacuum's one-loop K/2B (1.445 against the matching's 1.198). At the
  RG-improved vacuum with the matching's K/2B it is -0.019, -0.011 and -0.003 (ESTIMATE): +0.007 at k = 1/2, negligible
  at k = 1 and 2.
- Its pieces follow ln(s0/x) across both checks' points, so its variation from point to point mixes the scale with the
  vacuum's location (F10).
- The d_tau terms (F2). The RG-improved potential's field-dependent scale also enters the curvature part. Taken at the
  same scale as K and B (or, equivalently, with the fields run), xi_eff is higher by +0.0092, +0.0094 and +0.0102
  (ESTIMATE). That is most of the threshold at k = 1.
- With F2 and F3, xi_eff is about -0.043, -0.039 and -0.049.

## 5. The SM side and survival (out/ihr_sm.json)

| k | mu_m (GeV) | lambda(mu_m) | M_h (GeV) | H_max (GeV) | H_cl (GeV) | B(H_K1) |
|---|---|---|---|---|---|---|
| 1/2 | 1.82e13 | -0.007555 | 125.30 | 3.43e9 | 3.52e9 | 0 (no minimum) |
| 1 | 3.68e13 | -0.006169 | 125.89 | 1.22e10 | 1.25e10 | 8.9e4 (barrier) |
| 2 | 7.67e13 | -0.005699 | 126.18 | 2.20e10 | 2.25e10 | 2.0e6 (barrier) |

- Readings (H_max / H_K1):

| reading | k = 1/2 | k = 1 | k = 2 |
|---|---|---|---|
| central | 0.51 | 1.81 | 3.26 |
| M_t 172.28 (K1's quartic held) | 0.46 | 1.62 | 2.92 |
| M_t 172.86 | 0.57 | 2.01 | 3.64 |
| alpha_s 0.1171 | 0.61 | 2.17 | 3.96 |
| alpha_s 0.1189 | 0.42 | 1.50 | 2.68 |
| mu^2 = (h^2 + R)/4 | 0.55 | 1.97 | 3.56 |
| mu^2 = 4 (h^2 + R) | 0.45 | 1.59 | 2.87 |
| delta_thr = 0 | 0.66 | 2.04 | 3.34 |
| M_h,req (GeV) | 125.64 | 125.60 | 125.65 |
| margin M_h - M_h,req (GeV) | -0.35 | +0.28 | +0.54 |

- With K1's own quartic held, a heavier top raises K1's M_h and H_max, as Check IH's referee found.
- What decides (F1). H_max changes by a factor 1.21-1.27 per +0.1 GeV of matched M_h, against 1.08-1.10 per +0.01 in
  xi. Flipping k = 1 would take a shift of about -0.065 in xi; flipping k = 1/2, about +0.09. The matched quartic sets
  the label.
  - The matching's own uncertainty: its k-spread (0.88 GeV, a lower bound); and the omitted two-loop running of V0's
    couplings, which by analogy with the fixed-order values would move M_h by +1.70, +0.40 and -1.10 GeV (ESTIMATE),
    after which k = 2 rather than k = 1/2 would fail.
  - The corrections the record has computed flip nothing: the kappa term (-0.07 GeV at k = 2, which lowers H_max there
    by 15 %), the fields run (-0.03 GeV at k = 1), V2's freezing scale (-0.12 GeV at k = 2).
- The measured M_h (F1). The k = 1 value lies 0.69 GeV (6 sigma) above the measured 125.20 +- 0.11 GeV. With the
  measured M_h, H_max is 0.42, 0.46 and 0.42 H_K1 (0.49-0.51 with F2-F3). At k = 1 survival needs M_t <= 172.37 GeV or
  M_h >= 125.56 GeV.
- After inflation (F9), the inflationary minimum lies inside the flat-space barrier at every k.
- Even where it passes, only the bottom of the declared class [H_K1, 3e11 GeV] is safe: H <= 1.22e10 GeV at k = 1 and
  2.20e10 GeV at k = 2.

## 6. Labels and predictions

- k = 1 passes, k = 1/2 fails: **IHR-MARGINAL**.
- Predictions (PROTOCOL_IHR s.5, scored as written; the referee agrees with every score): Q1-Q6 and Q8-Q10 TRUE (Q1
  without debugging); Q7 MARGINAL (60 %).

## 7. Limits

- Everything in PROTOCOL_IH s.6 and DISPOSITIONS_IH applies. The two-loop potential (+14 %), the scale choice (-12 % to
  +9 %) and Z_hh (<= 3 %) are sized there and change no verdict here (F9).
- The d_tau terms of the RG-improved potential are neglected in the frozen values. Sized, they raise xi_eff by about
  0.01 at every k and H_max by about 9 % (F2).
- The threshold is the fixed-scale one-loop value at X's one-loop vacuum at x_k, with that vacuum's K/2B in its response
  (F3; +0.007 at k = 1/2).
- The decisive input is the matched M_h, and the margins lie inside the matching's own uncertainty (F1).

## 8. What it means for the record

- **Whether K1's recorded history survives inflation is undecided at the record's precision.**
  - It needs a matched M_h of about 125.6 GeV. The fixed-order two-loop matching gives 124.8-125.2 GeV (Check IH: fails
    by a factor 2.1 in H). The RG-improved matching gives 125.3-126.2 GeV and straddles the requirement.
  - The margins are a few tenths of a GeV, below the matching's own uncertainty.
  - With the measured M_h (125.20 GeV) it fails at central M_t and alpha_s, and it needs a top 0.2 GeV lighter.
- **The benchmark's cosmological history is tied to its predicted Higgs mass and to the top mass**, at the level of
  0.1-0.5 GeV. It is a conditional link: it rests on the declared inflaton class and on xi = 1/6. It is not a
  prediction.
- The rescues of Check IH stand as the clean options: a small-field inflaton with m_phi / H >= 4.3, or curvature
  couplings about 20 % away from 1/6.
- Nothing lowers the input count.
