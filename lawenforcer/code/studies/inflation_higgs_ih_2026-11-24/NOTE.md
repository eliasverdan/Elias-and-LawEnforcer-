# Check IH: the benchmark's light Higgs during inflation (24 Nov 2026)

**Status: IH-MARGINAL (the frozen label of PROTOCOL_IH s.4).**
- Refereed once (working/referee_ih/REFEREE_IH.txt): MAJOR REVISION of the reading. The label, the controls, the numbers
  and the prediction scores stand. **DISPOSITIONS_IH.txt takes precedence over this note.**
- Protocol frozen 2026-11-24T09:04:01Z (FREEZE_WITNESS_IH.txt). Deviations D1-D2 in DEVIATIONS_IH.txt; D2 is corrected by
  DISPOSITIONS_IH F2.

## In short

- **The light Higgs is tachyonic during inflation.** With xi = 1/6 for every scalar (the record's framework), the D5
  vev's response gives K1's light doublet an effective curvature coupling xi_eff = -0.042 at m_R:
  - the tree response (1/6)(1 - K/2B) = -0.033, with the record's two-loop K and B at x = 1;
  - plus a one-loop curvature threshold of -0.009 from the heavy vectors and fermions.
  - Its inflationary mass is m^2 = 12 xi_eff H^2 = -0.50 H^2. xi_eff barely runs below m_R (-0.044 at 1e10 GeV).
- **The computed bound.** With the one-loop curved-space SM potential, RG-improved, the light Higgs survives the last 60
  e-folds only for **H <= H_max = 3.15e9 GeV**. The inputs are central: M_t 172.57 GeV, alpha_s 0.1180, and K1's
  two-loop matched quartic (M_h 125.17 GeV).
  - That is 2.1 times below H_K1 = 6.75e9 GeV, the lowest Hubble rate the record's declared inflatons allow for K1's
    history (DISPOSITIONS_VC F1).
  - At H_K1 the light Higgs has no inflationary minimum at all: it rolls classically.
  - The referee reproduced every case with independent code.
- **Label IH-MARGINAL, and what it rests on.** The central case and 12 of the 14 variations fail. The two that pass,
  M_t one sigma low and alpha_s one sigma high, hold M_h at its measured value (DISPOSITIONS_IH F1).
  - Whether K1's history survives is set by the Higgs quartic at 1e10-1e11 GeV.
  - With the measured M_h it holds for M_t <= 172.36 GeV (0.7 sigma low) or alpha_s >= 0.1186 (0.6 sigma high).
  - With K1's own matched quartic, no SM input within 3.8 sigma rescues it. It needs a matched lambda(m_R) >= -0.0074,
    i.e. M_h >= 125.57 GeV at central inputs.
    - The record's two-loop treatment (b) does not give that (124.8-125.2 GeV).
    - Its RG-improved matching does at k = 1 and 2 (125.89 and 126.18 GeV).
- **Against Check VC's estimate.**
  - At VC's own inputs the computed bound is 1.1-2.1e9 GeV (0.10-0.11 Lambda_I), as VC estimated.
  - Check LD's re-matching raised the benchmark's M_h to 125.17 GeV, the MS-bar instability scale Lambda_I to 3.0e10 GeV,
    and the bound to 3.15e9 GeV.
  - The shortfall of K1's history is a factor 2.1 (VC: about 7, an ESTIMATE).
- **What would rescue K1's history at central inputs** (one at a time):
  - a small-field inflaton with m_phi / H >= 4.3 (VC estimated 10-15);
  - xi_eff(m_R) >= -0.0024 instead of -0.042: the doublets' xi = 0.206 instead of 1/6 (with D5 at 1/6), or D5's
    xi = 0.134 (with the doublets at 1/6). These are tree-level linear estimates;
  - a larger Higgs quartic at 1e10-1e11 GeV, as above.
- **The theory uncertainty is mostly the matched quartic lambda(m_R), i.e. the benchmark's M_h.**
  - H_max grows by a factor 1.2 per +0.1 GeV of matched M_h.
  - xi_eff's own spread moves H_max by at most -28 % / +90 %: -0.042 to -0.055 over the protocol's cases, -0.087 to
    -0.006 over the record's one-loop matchings.
  - The leading two-loop potential terms raise H_max by about 14 % (ESTIMATE). The scale choice and N move it by 12 % or
    less, and the curved-space loop terms by 0.3 %.
- Nothing lowers the input count.

## 1. Question and protocol

- Question (PROTOCOL_IH s.1): with xi = 1/6 for every scalar, what is the largest Hubble rate H_max at which K1's light
  Higgs survives the last N = 60 e-folds, with the one-loop curved-space potential, RG-improved? Does K1's recorded
  history, H_inf >= H_K1 = m_phi / 2 = 6.747e9 GeV, meet it?
- Why: Check VC's Part H (VC-H-VIOLATED) rested on an ESTIMATE (H_inf <~ 1e9 GeV), and its referee (F1) fixed H_K1 from
  K1's recorded inflaton mass. The author chose "Inflation calculation" on 24 Nov.
- Method (s.2):
  - Part A: xi_eff at the matching scale is (1/6)(1 - K/2B), with Check LD's K and B, plus a one-loop curvature threshold
    delta_thr computed on Check VC's subspace X (heavy-only convention H, one-loop light direction r1).
  - Part B: two-loop SM running below the matching scale (the record's glh_lib), and one-loop running of xi.
  - Part C: V(h; H) = (1/2) xi R h^2 + (1/4) lambda h^4 + the one-loop curved-space V1, with R = 12 H^2 and
    mu^2 = h^2 + R. The mass shifts are Markkanen, Nurmi, Rajantie, Stopyra 2018, Landau gauge. Survival requires the
    Hawking-Moss / stochastic criterion B = 8 pi^2 Delta V / (3 H^4) >= 3N = 180.
  - Part D: K1's history and the rescues.
  - Variations V1-V14 (s.2.5):
    - M_t and alpha_s at +-1 sigma, with the measured M_h ("way (ii)");
    - the measured M_h;
    - the one-loop matching; the matching at x = 0.5 and 2; no threshold;
    - the scale choice x4 and x1/4 in mu^2; flat-space loops; N = 50 and 70.
- Labels (s.4): IH-SAFE if H_max >= H_K1 in the central case and in every variation; IH-VIOLATED if it is below in all
  of them; IH-MARGINAL otherwise.

## 2. What was built (working/)

- ih_common.py: the protocol assert, the constants, and the inputs read from Checks LD, VC and BV.
- ih_x.py: IHSub (Check LD's LDSub with the curvature threshold dV_R and its analytic gradient, plus the shifted-mass V1
  for control C5). It also holds the (s, s_L) minimisation, the Hessians, Check VC's K/2B diagnostic, the direct
  response and the alignment rounds.
- ih_xi.py: Part A (ih_xi_run1_output.txt, out/ih_xi.json; 349 s).
- ih_sm_lib.py: the profiles, the curved-space potential, the stationary-point finder, B(H), H_max, H_cl, and controls
  C4 and C6.
- ih_sm.py: Parts B-D (ih_sm_run1_output.txt, out/ih_sm.json; 96 s).
- ih_score.py: ih_score_run1_output.txt, out/ih_score.json.
- Expected outcomes were written into the drivers' headers before their first runs. Every engine module's sha256 is in
  the JSON provenance, and the referee found every hash matching (DISPOSITIONS_IH F7).
- Two equivalent substitutions are stated in DISPOSITIONS_IH F8: IH-C1 runs through ld_x.LDSub at Check BV's point, and
  Part D uses brentq.

## 3. Controls and deviations

| control | result |
|---|---|
| IH-C1 (Check VC reproduced) | K/2B 1.220960 (target 1.2210); m^2/H^2 -0.442080 at H = 0.005 m_R (target -0.44208): PASS |
| IH-C2 (response on X) | xi_dir against the formula: -3.1e-6, +1.1e-7, -1.3e-6 at x = 0.5, 1, 2; X's K/2B against Check LD's plane: 8.9e-8, 3.8e-7, 2.0e-5 relative: PASS |
| IH-C3 (SM side) | Check VC's Lambda_I and lambda(M_t) reproduced exactly: PASS |
| IH-C4 (curved V1) | (a) 2.4e-16; (b) RG consistency of the h^4 and R h^2 terms, 6.8e-16: PASS |
| IH-C5 (dV_R) | gradient 2.7e-11 and 2.0e-11; R-coefficient against d/dR of the shifted-mass V1, 5.9e-9 and 1.2e-8: PASS |
| IH-C6 (finder) | h_min, h_bar and Delta V to 2e-13 (after D1): PASS |

- **D1** (before ih_sm.py's first run): the frozen derivative step 1e-4 moves each root by O(1e-8), more than C6's
  1e-9. The root refinement uses a Richardson combination. This changes root locations only; Delta V and B are
  unaffected (referee F9).
- **D2**, as corrected by DISPOSITIONS_IH F2. delta_thr alone depends on the matching scale: -0.021, -0.0088 and -0.0017
  at x = 0.5, 1 and 2.
  - Its explicit mu-dependence cancels against the running of K/2B at the same scale, which the protocol pairs with it.
  - The light field's one-loop normalisation Z_hh is omitted, as in the record's matching. It enters only as
    xi_eff -> xi_eff / Z_hh, below about 0.003, i.e. at most 4 % in H_max (ESTIMATE).
- The debug run that found D1 left no file; such runs will be archived in future (F7).

## 4. Part A: the curvature coupling at the matching scale (out/ih_xi.json)

On X at one loop: convention H, projection on r1, joint vacuum and tuning. The alignment converged in 2-3 rounds.

| x | K/2B (X) | xi_dir, no threshold | xi_dir, with threshold | delta_thr |
|---|---|---|---|---|
| 0.5 | 1.39542 | -0.06591 | -0.08703 | -0.02113 |
| 1 | 1.22088 | -0.03681 | -0.04560 | -0.00879 |
| 2 | 1.02539 | -0.00423 | -0.00590 | -0.00167 |

- The response is linear in R: |Delta xi| <= 2.7e-4 between H = 0.005 and 0.02 m_R. At the physical H, about 1e-4 m_R,
  the extrapolation term is below 1e-8.
- The referee reproduced delta_thr by a different route (the full shifted-mass V1 at finite R): -0.021126, -0.008784,
  -0.001668.
- The matching cases, xi_eff = (1/6)(1 - K/2B) + delta_thr with the record's K and B:

| case | K/2B | (1/6)(1 - K/2B) | delta_thr | xi_eff | lambda(x m_R) | M_h (GeV) |
|---|---|---|---|---|---|---|
| central: two loops, x = 1 | 1.19734 | -0.03289 | -0.00879 | **-0.04168** | -0.008646 | 125.17 |
| V6: one loop, x = 1 | 1.22088 | -0.03681 | -0.00879 | -0.04560 | -0.009789 | 124.82 |
| V7: (b), x = 0.5 | 1.14823 | -0.02471 | -0.02113 | -0.04583 | -0.008358 | 125.10 |
| V8: (b), x = 2 | 1.31988 | -0.05331 | -0.00167 | -0.05498 | -0.010183 | 124.83 |

- Every case is tachyonic. Because K/2B sits near 1, xi_eff = (1/6)(1 - K/2B) amplifies the record's B uncertainty
  (computation CB): at one loop alone it runs from -0.066 to -0.004 over x = 0.5-2.
- Under treatment (b) the threshold halves the spread over 0.5-2 m_R: 0.013 with it, against 0.029 without (F2).

## 5. Parts B and C: the potential during inflation and survival (out/ih_sm.json)

- Central profile: lambda(M_t) 0.126114 (M_h 125.17 GeV).
  - The MS-bar lambda crosses zero at Lambda_I = 3.0e10 GeV. The flat one-loop potential turns negative only at
    Lambda_eff = 1.70e11 GeV (5.7 Lambda_I). That is why the barrier sits above Lambda_I (h_bar = 3.1 Lambda_I).
  - xi runs from -0.0417 at m_R to -0.0442 at 1e10 GeV.
- The central H_max is 3.15e9 GeV. There the inflationary minimum sits at h_min = 6.3e10 GeV (20 H) and the barrier top
  at h_bar = 9.4e10 GeV.
  - B falls steeply: 1853 at 2.8e9 GeV, 180 at 3.148e9, 10 at 3.25e9, and 0 (no minimum) from H_cl = 3.27e9 GeV.
  - So the bound is essentially the classical one: H_max = 0.95-0.97 H_cl in every case. The doublet's h^3 measure
    moves it by -1.6e-4 (referee F13).
- Every case:

| case | H_max (GeV) | H_max / H_K1 | H_cl (GeV) | Lambda_I (GeV) | Lambda_eff (GeV) | passes |
|---|---|---|---|---|---|---|
| central | 3.15e9 | 0.47 | 3.27e9 | 3.0e10 | 1.70e11 | no |
| V1 M_t 172.28, measured M_h | 9.22e9 | 1.37 | 9.54e9 | 8.9e10 | 5.33e11 | **yes** |
| V2 M_t 172.86, measured M_h | 1.37e9 | 0.20 | 1.43e9 | 1.28e10 | 7.0e10 | no |
| V3 alpha_s 0.1171, measured M_h | 1.26e9 | 0.19 | 1.32e9 | 1.18e10 | 6.4e10 | no |
| V4 alpha_s 0.1189, measured M_h | 1.06e10 | 1.56 | 1.09e10 | 1.03e11 | 6.20e11 | **yes** |
| V5 measured M_h 125.20 | 3.32e9 | 0.49 | 3.45e9 | 3.16e10 | 1.80e11 | no |
| V6 one-loop matching | 1.62e9 | 0.24 | 1.68e9 | 1.59e10 | 8.8e10 | no |
| V7 matching x = 0.5 | 2.69e9 | 0.40 | 2.78e9 | 2.65e10 | 1.50e11 | no |
| V8 matching x = 2 | 1.53e9 | 0.23 | 1.58e9 | 1.64e10 | 9.1e10 | no |
| V9 no threshold | 3.48e9 | 0.52 | 3.66e9 | 3.0e10 | 1.70e11 | no |
| V10 mu^2 / 4 | 3.42e9 | 0.51 | 3.55e9 | 3.0e10 | 1.70e11 | no |
| V11 mu^2 x 4 | 2.78e9 | 0.41 | 2.89e9 | 3.0e10 | 1.70e11 | no |
| V12 flat-space loops | 3.16e9 | 0.47 | 3.28e9 | 3.0e10 | 1.70e11 | no |
| V13 N = 50 | 3.16e9 | 0.47 | 3.27e9 | 3.0e10 | 1.70e11 | no |
| V14 N = 70 | 3.14e9 | 0.46 | 3.27e9 | 3.0e10 | 1.70e11 | no |

- B is monotonic in H in every case, and no case is flagged. H_max / Lambda_eff = 0.016-0.021 and H_max / Lambda_I =
  0.093-0.116 in every case.
- What moves H_max (referee; DISPOSITIONS_IH F1, F4, F5):
  - the matched M_h: x1.2 per +0.1 GeV. V6 and V8 fall mostly through their M_h (124.82, 124.83 GeV); their xi alone
    moves the central H_max by only -4 % and -11 %;
  - xi(m_R): roughly H_max ~ |xi|^-0.45. Values: -0.087: 2.26e9; -0.0417: 3.15e9; -0.01: 5.25e9; 0: 7.48e9 GeV;
  - the leading two-loop top terms of the potential: +14 % (3.60e9 GeV; ESTIMATE);
  - not varied by the protocol (measured M_h, central M_t): M_h's +-0.11 GeV gives -18 % / +23 %; the +-0.0003 theory
    error of the lambda(M_t) conversion gives -23 % / +31 %. Neither flips a case.
  - The record's other matchings span far more: below 1e8 GeV for one loop at 0.5 m_R (M_h 122.06 GeV), and above 3e11
    for one loop at 2 m_R (127.53 GeV). The record reads treatment (b).
- Check VC's inputs (F3): with BV's quartics and the record's (M_h 124.56-124.92 GeV), H_max is 1.17e9, 1.61e9 and
  2.12e9 GeV (VC's xi), or 1.07-1.94e9 with the threshold. That is 0.10-0.11 Lambda_I, as VC estimated.

## 6. Part D: K1's history and what would rescue it

- At central inputs: H_K1 / H_max = 2.14, and at H_K1 the light Higgs has no inflationary minimum. No part of the
  declared class's range [H_K1, 3e11 GeV] is safe.
- A small-field inflaton: m_phi / H >= 1.3494e10 / 3.15e9 = 4.3 (supersedes VC's 10-15).
- Curvature couplings: xi_req = -0.0024 at m_R, against -0.0417.
  - With D5 at 1/6 the doublets need xi_d = 0.206 (+24 %); with the doublets at 1/6, D5 needs xi_D5 = 0.134 (-20 %).
  - These are tree-level linear estimates. At xi != 1/6 the heavy scalars' own curvature loop shifts add a further
    threshold of order 1e-3 (ESTIMATE).
- The Higgs quartic at 1e10-1e11 GeV (F1):
  - with the measured M_h: M_t <= 172.36 GeV (-0.7 sigma), or alpha_s >= 0.1186 (+0.6 sigma), or M_h >= 125.57 GeV at
    central M_t and alpha_s (3.4 sigma above the measured value);
  - with K1's own matched quartic (way (i)): the +-1 sigma SM variations all fail (0.38-0.57 H_K1), in the opposite
    direction. A rescue needs M_t >= 174.48 GeV (+6.6 sigma) or alpha_s <= 0.1146 (-3.8 sigma), or a matched
    lambda(m_R) >= -0.00735 (M_h >= 125.57 GeV);
  - Check LD's RG-improved matched values 125.30, 125.89 and 126.18 GeV give 0.59, 1.96 and 3.79 H_K1, with the central
    xi_eff (the xi_eff of those matchings was not computed).
- After inflation (referee F14): the inflationary minimum lies inside the flat-space barrier (central: flat top
  1.32e11 GeV against h_min 6.3e10 at H_max; V1: 4.14e11 against 1.04e11 at H_K1). The return to the electroweak vacuum
  is not blocked classically. The oscillating R of reheating is weak (q <~ 0.1; ESTIMATE).

## 7. Labels (frozen)

- H_max >= H_K1 in V1 and V4 only; the central case and V2, V3, V5-V14 fail: **IH-MARGINAL**.
- Reading (DISPOSITIONS_IH F1): K1's recorded history fails at central inputs by a factor 2.1 in H. The margin comes from
  the Higgs quartic at 1e10-1e11 GeV.
  - With the measured M_h, K1's history holds for M_t <= 172.36 GeV or alpha_s >= 0.1186.
  - With K1's own matched quartic it needs a matched M_h >= 125.57 GeV. Treatment (b) does not give that; the
    RG-improved matching does at k = 1 and 2.
  - Had V1-V4 been frozen with K1's own quartic, the label would read IH-VIOLATED.

## 8. Predictions (PROTOCOL_IH s.5, scored as written; the referee agrees with every score)

| | prediction | outcome |
|---|---|---|
| Q1 | controls pass after debugging (85 %) | TRUE (after D1) |
| Q2 | xi_eff(m_R) in [-0.045, -0.020] (85 %) | TRUE (-0.0417) |
| Q3 | delta_thr(1) of size below 0.005 (70 %) | **FALSE** (-0.0088) |
| Q4 | xi runs by less than 0.005 to 1e10 GeV (90 %) | TRUE (-0.0025) |
| Q5 | Lambda_eff >= 3 Lambda_I (60 %) | TRUE (5.7) |
| Q6 | central H_max in 1e9-1e10 GeV (75 %) | TRUE (3.15e9) |
| Q7 | central H_max above 1e9 GeV (70 %) | TRUE |
| Q8 | central H_max below H_K1 (80 %) | TRUE (0.47 H_K1) |
| Q9 | label VIOLATED 45 % / MARGINAL 50 % / SAFE 5 % | MARGINAL (50 %) |
| Q10 | needed m_phi / H in [2, 15] (65 %) | TRUE (4.3) |
| Q11 | xi_req in [-0.03, 0.03] (65 %) | TRUE (-0.0024) |
| Q12 | flat-space loops move H_max by < 20 % (80 %) | TRUE (+0.3 %) |
| Q13 | nothing lowers the input count (99 %) | TRUE |

## 9. Limits

- The potential: one loop in curved space with two-loop running. The leading two-loop terms move H_max by about +14 %
  (ESTIMATE). The dropped R^2 ln M^2 terms move it by -2.5e-5 (referee F12).
- xi_eff: the tree response with the record's K and B, plus a one-loop curvature threshold. The record's B is
  uncontrolled (computation CB). The light field's normalisation Z_hh is omitted, which is worth below about 0.003 in xi
  (F2).
- Exact de Sitter over the last N e-folds and the Hawking-Moss exponent without prefactors. The criterion does not
  decide: H_max is within 3-5 % of the classical H_cl.
- The EFT below m_R with adiabatic heavy fields. It is sound at the scales involved (F14).
- After inflation: only the classical return and a reheating estimate (F14). Check VC's thermal results stand.

## 10. What it means for the record

- **VC-H-VIOLATED is now computed, not estimated, and it is marginal.**
  - At K1's two-loop matching and central SM inputs, K1's recorded history fails by a factor 2.1 in H. At H_K1 the
    light Higgs has no inflationary minimum.
  - It holds within one sigma of M_t or alpha_s if M_h is held at its measured value.
  - In K1's own matched profile it needs a matched M_h >= 125.57 GeV, which the record's RG-improved matching gives and
    treatment (b) does not.
- **The cause is the record's conformal coupling.** xi = 1/6 for every scalar is attributed to the spectral action.
  Through the D5 vev's response it makes K1's light Higgs tachyonic during inflation (xi_eff = -0.042). The scalon's
  softness (K/2B = 1.2) amplifies the effect.
- **The rescues are cheaper than VC estimated:**
  - a small-field inflaton with m_phi / H >= 4.3, rather than 10-15;
  - or curvature couplings about 20 % away from 1/6;
  - or a 0.7 sigma lighter top (with the measured M_h).
  Each restricts the declared inflaton class or a premise. None removes an input.
- **The benchmark's cosmological history is tied to its M_h.** H_max grows by a factor 1.2 per +0.1 GeV of matched M_h.
  The record's M_h spread across matchings (Check BV, LD, RI) is therefore also a spread in whether K1's history works.
- Nothing lowers the input count.

## 11. Record lines applied (after the referee)

- Riders: Check VC's NOTE; the TC SCOPING (its Check VC rider's estimate); ranking RK (Rider 6); the premise inventory
  (Rider 13); the GL mechanisms NOTE.
- Memory: inflation-higgs-ih-2026-11-24.md, plus the Check VC memory and the index.

## Rider, 24 Nov 2026 (check IH-R; appended, the lines above are unchanged)

- This check repeated at the record's RG-improved matching: `../inflation_ri_ihr_2026-11-24/` (refereed once, MAJOR
  REVISION of its reading; `DISPOSITIONS_IHR.txt` takes precedence). Frozen label: IHR-MARGINAL.
  - With that matching's quartic (M_h 125.30, 125.89 and 126.18 GeV at k = 1/2, 1, 2) and its own xi_eff (-0.059,
    -0.049, -0.059), K1's history survives at k = 1 and 2 (1.81 and 3.26 H_K1) and fails at k = 1/2 (0.51).
  - Each verdict rests on the matched M_h against about 125.6 GeV, by margins of -0.35 to +0.54 GeV. These lie below
    the matching's own uncertainty. With the measured M_h it fails at every k (0.42-0.51 H_K1).
- So s.10's reading becomes: whether K1's history survives inflation is undecided at the record's precision. The
  fixed-order matching fails, and the RG-improved one straddles the requirement. Nothing lowers the count.
