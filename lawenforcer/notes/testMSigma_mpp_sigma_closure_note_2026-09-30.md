# Test M-Sigma: Test M with the multiplet its n needs -- frozen protocol (30 September 2026)

*Written from the author's design brief (`notes/test_msigma_2026-09-30/design_brief.txt`) for item 1 of
`notes/outside_dynamics_2026-09-30/SCOPING.md` sec. 2 (scoping: `S1_planck_criticality.txt` secs. B2 and C1). Revised
with the author's decisions on the round-1, round-2 and round-3 referee reports
(`notes/test_msigma_2026-09-30/referee_r1.txt`, `referee_r2.txt`, `referee_r3.txt`). Frozen before any computation of
its decisive quantities.*

*It uses Test M's engine unchanged and the map's validated fit rule with two declared changes (the n range and item 2,
sec. 1.2). It adds one declared code path (the Sigma threshold wrapper), Test LD's damped M_t solve (R7) and a census
of all roots with a coverage requirement (secs. 1.3, 1.6). It judges the kill with the engine's own spread (sec. 1.4),
and reads some recorded numbers as declared inputs (sec. 0.5). Everything above the marker line at the end of this
protocol is frozen. Results are appended below it.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **Test M** (`RESULTS_2026-09-25_mpp_parity_top_mass.md`) and the **(k_tr, n) map**
  (`RESULTS_2026-09-27_planck_boundary_map.md`) impose the multiple-point conditions at a transition scale k_tr:
  lambda_h = lambda_hs = lambda_s = 0 and beta_lambda_h = 0 at k_tr. They use left-right parity, content LRT and the
  seesaw target m_nu3 = 0.050 eV, and they fit M_h = 125.20 GeV with the Dirac ratio n = y_nu^2/y_t^2 at m_R.
  - The map's label is TARGET (edge-limited): W_exp = 10^16.12-10^17.77 GeV (grid [16.25, 17.77]). The fit needs
    n = 1.13-1.49 there, and M_t >= 172.66 GeV all along the fitted curve.
- **The content gap.** A renormalisable n != 1 needs a (15,2,2) component in the light Higgs, i.e. a Sigma(15,2,2).
  - The engine omits Sigma. A complex Sigma shifts the PS one-loop gauge coefficients by (+16/3, +5, +5).
  - Sigma must lie below about 2-4 x 10^15 GeV for perturbative mixing. That limit is an inference (S1 sec. B2 [I]),
    and it assumes a mixing quartic lambda' ~ 4 pi and Y15 ~ sqrt(4 pi).
- **The question.** Does the multiple-point-plus-parity fit survive once the content includes the Sigma that its own n
  requires?
  - This is a closure test: it can only kill. It adds no input (Sigma is implied by n != 1, and M_Sigma is a declared
    band), and it predicts nothing new. It tests no principle for k_tr or n.
- **What the test isolates.** It isolates Sigma's gauge running, the parameter-free part of the content change. The
  Yukawa and mixing effects, intrinsic to every realisation of n != 1, are an unquantified systematic of either sign
  (sec. 0.3, caveat C-r).

### 0.2 Rules

1. **Freezing.** The sha256 of this file's raw bytes up to and including the marker line is set in
   `scripts/msig_common.py` (EXPECTED_SHA) at the freeze. Every script checks it at start-up. Until then EXPECTED_SHA
   is 'TO_BE_FROZEN', and every real run refuses to start.
2. **Files.**
   - Scripts `scripts/msig_common.py`, `scripts/msig_controls.py` and `scripts/msig_run.py`.
   - Logs `results/msig_<job>_runN_output.txt`: a tee of stdout and stderr, in ASCII, one per run.
     - An existing log of the same run number is never overwritten; failed runs are kept.
     - Every log prints the sha256 of its script and of `msig_common.py`.
   - Records `results/msig_<job>_runN.json` (never overwritten) and `results/msig_<job>.json` (the latest run).
   - Census checkpoints `results/msig_census_<member>_<part>_runN_checkpoint.jsonl`: append-only, a header line and
     one line per finished census point (sec. 1.6).
3. **Imported code, unchanged, with its sha256 checked at start-up (K1):**
   - `pt_engine.py` 726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777
   - `pl_common.py` d3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e
   - `jl_common.py` 125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69
   - `mp_common.py` 9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0
   - `pbm_common.py` 5fd41f32b0da041d764d86a754b832f4b0ab62e1887ad4ecf6c7e5aacaa49ef9, the map's run-2 version with
     the validated fit rule. Importing it has no side effect. Its startup(), save_json() and load_json() are not
     called. Its helpers guess_state, solve_fixed, kw_of, mkstate, snap, point_record, _valid and fmt are used
     unchanged.

   None of these modules' startup() is called.
   - **Copied from pbm_common.py:** its four fit-rule functions _fallback_fit, _scan_roots, fit_nstar and
     _fit_nstar_rule, into `msig_common.py`. They are verbatim except where marked:
     - [range]: the n range as a parameter;
     - [item 2]: sec. 1.2;
     - [census]: the scan's stop rule as a parameter;
     - [records]: the point records gain y_t(m_R), M_s/m_R and the per-coupling perturbativity maxima (records only),
       and the recorded scan roots gain their failing conditions and f values (sec. 1.4).

     K10 checks that, with the map's range and without item 2, they reproduce pbm_common's functions exactly, apart
     from the added record fields.
   - **Copied from pbm_run.py:** windows, pts_first, edge and interp, verbatim. pbm_run.py is not imported, because it
     runs the map's start-up at import.
4. **Run-time rebindings and additions** (this process only; disclosed in `msig_common.py`'s docstring):
   - R1: pl_common's rebinding of pt_engine.upper_start, as in Test M and the map.
   - R2: jl_common.swap_content, as in Test M and the map.
   - R3, **the Sigma threshold wrapper** (sec. 0.4). pt_engine.integrate and pt_engine.down_run are replaced by
     wrappers. They are pure pass-throughs unless a threshold member is set.
   - R4, **content registration.** The keys 'LRT+S', 'LRT+Sr', 'LR0+S', 'LR+S' and 'LRT+X' are added to
     mp_common.CONTENTS (secs. 0.3, 2). The existing keys are untouched, which is checked at start-up.
   - R5 and R6, **record only.** pl_common.run_point records the last integration error of a failed down-run, and
     the first code-type exception of the solve (TypeError, KeyError, AttributeError, NameError, IndexError).
     mp_common.q_at records every failed solve with its exception type, that last error and its code-type exception.
     Both record and re-raise only (a BaseException passes through untouched), so by code inspection they change no
     result. K2 and the dry curve anchors confirm it: they are bit-identical to the map's records, which were made
     without R5 and R6 (dn* 0, dM_t 0).
   - R7, **the damped solve** (Test LD's declared repair, its deviations D1-D2). pl_common.solve_Q is replaced by
     ld_run.ld_solve_Q, copied verbatim into `msig_common.py` (from `scripts/ld_run.py`, sha256
     1a2813444a137cd4f5130f3cd85a2d5a66979a31dad9a700c0c7936df82026ed, its lines 188-210), plus a record of every run of
     its damped branch.
     - It runs Test M's solve_Q first. Wherever that converges, the result is bit-identical.
     - On any failure it iterates Mt_in <- (Mt_in + Mt_new)/2, up to 80 steps, from the original guess and M_t. A fixed
       point of the damped map is a fixed point of the original one, so the model is unchanged.
     - mp_common.q_at calls pl_common.solve_Q by attribute, so every solve goes through R7.
     - Every run of the damped branch is recorded, with n, k_tr and its outcome.
     - R7 can change the solution where Test M's solve failed from the continuation state (round 3, point e). The
       damped branch acts on q_at's first attempt, from the state, before q_at's fallback start. The Sigma-removed dry
       comparisons report any difference. K14 checks R7.
   - No other rebinding is made.
5. **The control gate.** Every job of `msig_run.py` aborts unless the controls record of the same run number records
   every control (K1-K14, K11b included) passing, and was made under the same prefix by the same `msig_common.py`.
   - K13 computes with Sigma, so in a real run it runs only after the freeze. It is part of the gate for the decisive
     jobs.
   - A K13 pair whose solves did not converge is "not evaluable (solver)". It passes the gate, and K13's status is
     printed next to the verdict (sec. 2).
6. **Deviations** from this protocol are recorded in the results, with the reason. Outputs outside secs. 1.1-1.6 may be
   reported, but they change no label.
   - A code failure (status 'exception', sec. 1.3) makes the member INCONCLUSIVE, unless the fault is repaired and the
     repair recorded as a deviation. It never counts as an unsolved point.
   - **A failed solve that recorded a code-type exception** (TypeError, KeyError, AttributeError, NameError,
     IndexError; round 3, point b) is also a code failure. pl_common.solve swallows exceptions raised inside run_point
     (residual 10^3), so they would otherwise look like non-convergence. This holds for the member's curve (the anchor
     included), its census, C4 (whose solves count as the central member's) and K13 (sec. 2).
7. **Runtime.** The Codex CPython 3.12 runtime (3.12.14; numpy 2.5.3 and scipy 1.18.1 from `scripts/_deps`), run from
   `scripts/` with PYTHONIOENCODING=utf-8, as for the map.
8. **Development switches.** Three switches exist for the pre-freeze dry runs of sec. 0.6:
   - MSIG_DRY=1: output only to `notes/test_msigma_2026-09-30/dry/`, never to `results/`;
   - MSIG_NO_SIGMA=1: Sigma removed from every member;
   - MSIG_GRID: a subset of the grid (for the curve and the census).

   A real run refuses all three. A dry run of `msig_run.py` refuses to start without MSIG_NO_SIGMA=1. In a dry run,
   any Q solve, fit or starting-guess gauge fit whose content carries a (15,2,2) multiplet aborts (a blindness guard in
   the wrapper).

### 0.3 The model (declared)

- **Content.** LRT plus a complex Sigma, in the engine's complex-multiplet bookkeeping:

  ```
  [('1','2','2',1), ('4','1','2',1), ('4','2','1',1), ('1','1','3',1/2), ('1','3','1',1/2), ('15','2','2',1)]
  ```

  - One-loop gauge coefficients (SU(4), SU(2)_L, SU(2)_R): b(LRT) = (-10, -2, -2) and b(LRT+Sigma) = (-14/3, 3, 3).
  - Two-loop: b_ab(LRT) = [[-117/2, 15/2, 15/2], [75/2, 26, 3], [75/2, 3, 26]]. Sigma adds
    [[896/3, 48, 48], [240, 65, 45], [240, 45, 65]]. These come from pt_engine.ps_gauge_coeffs. K6 checks them against
    the hand values, and the referee reproduced them independently.
  - Parity is kept. Sigma is left-right symmetric, so b_L = b_R, and g_L = g_R on the whole PS trajectory.
- **Sigma enters the PS gauge running only, at one and two loops.** This is the part of the content change that has no
  free parameter, and the test isolates it.
- **The truncation, its size and its sign.** Sigma's Yukawa couplings and its quartics and portals are not in the
  engine.
  - **The relation.** n != 1 fixes only a product. Let theta be the Phi-Sigma mixing angle of the light doublet, and
    T^15 = diag(1,1,1,-3)/(2 sqrt6). Then:
    - y_t = Y1 cos(theta) + Y15 sin(theta)/(2 sqrt6);
    - y_nu = Y1 cos(theta) - 3 Y15 sin(theta)/(2 sqrt6);
    - so r = Y15 tan(theta)/(2 sqrt6 Y1) and Y15 = 2 sqrt6 r Y1 cot(theta).

    r is the admixture on the small Clebsch branch of n = ((1 - 3r)/(1 + r))^2, i.e. r = (1 - sqrt n)/(3 + sqrt n).
  - **The dropped Sigma-Yukawa loops.** Above M_Sigma the whole (15,2,2) runs with Y15. Its loops add
    C2(4) (Y15/Y1)^2 = 45 r^2 cot^2(theta) of Phi's Yukawa contribution to the quark and lepton anomalous dimensions,
    and a share to the two-loop Yukawa trace of the gauge betas.
    - At theta = 45 deg they are 1.1 % (n = 1.13), 5 % (1.30), 12 % (1.49), 15 % (1.56), 40 % (n = 2), 108 % (3) and
      180 % (4) of Phi's (referee, ref_arith).
    - The brief's "O(r^2) <= 0.3 %" understates them. r^2 itself is 0.3 % only for the map's n range.
  - **The mixing quartics.** For non-small theta the light doublet is partly Sigma.
    - Its quartic at m_R, and the multiple-point condition, then acquire sin^2(theta)-weighted Sigma and Phi-Sigma
      quartics, which gauge boxes (g4^4 ones for Sigma) drive away from zero below k_tr.
    - The engine's identification (lambda_h = the light-Higgs quartic, with beta_lambda_h(k_tr) from Phi's couplings
      only) holds only as theta -> 0, where Y15 -> infinity at fixed r. No theta makes both effects small for
      r = 0.02-0.05, and less so for a Sigma-raised n*.
  - **The heavy members.** In the declared content the only mixing term is the quartic Phi Sigma X_R X_R^dag, so
    sin(theta) ~ lambda' w^2/M_Sigma^2, with w = 2 m_R/g_R ~ 1.6 x 10^14 GeV.
    - At 10^15 GeV, sin(theta) ~ 0.027 lambda' and Y15 ~ 3.2/lambda' for r = 0.035 and Y1 ~ 0.5.
    - The dropped loops are then ~40 % of Phi's at lambda' = 4 pi, and larger at 3 x 10^15 GeV. That is S1's limit.
  - **Signs.** Y15 raises the fermion anomalous dimensions, so y_t falls faster below the multiple-point y_t(k_tr), and
    it slows g_L's growth through the two-loop trace, so y_t(k_tr) is smaller: both lower M_t at fixed n. The mixing
    quartics lower the light quartic, which lowers n* and raises M_t. The net sign after the refit is not fixed.
  - **Size.** A percent-level change of the Yukawa running over the 6-11 e-folds from m_R to k_tr shifts M_t by an
    order of a few tenths of a GeV at fixed n, even for the central member at maximal mixing (the refit absorbs part).
    That is comparable to the 0.38-0.49 GeV headroom of the LRT curve.
  - **Caveat C-r.** The Yukawa and mixing effects are an unquantified systematic of either sign, larger for the heavy
    members. It can move a label either way.
    - Recorded at every fit and every census root: r, r^2, 45 r^2 (the dropped loops relative to Phi's at
      theta = 45 deg), and Y15(theta = 45 deg) = 2 sqrt6 |r| y_t(m_R).
    - These are flagged in W_exp and at M_t,min (sec. 1.4).
  - **Caveat C-q.** With no Yukawa to offset the gauge boxes, Sigma's own quartics run negative below k_tr under the
    multiple-point boundary, so the potential is unbounded along Sigma in the truncated model. Test M's X_L, T_L and T_R
    would behave the same way, and no positivity condition is imposed on them, as in Test M. It is an extra instability
    of the truncated model, so it weakens SURVIVES only.
- **Other declared approximations.**
  - beta_lambda_h(k_tr) involves only Phi's couplings, in the engine's one-doublet description (C-r says what that
    assumes).
  - No threshold corrections at M_Sigma (the step approximation): the couplings are continuous, and b and b_ab step.
  - The heavy states are removed at the matching scale (Test M's A.1 rule). Sigma leaves at M_Sigma: at the matching
    scale for the central member and the real variant, and at its threshold for the other members.
- **Caveat C-2L: the two-loop Sigma terms are large, and some are absent.**
  - With Sigma, K1 sum_b b_Lb g_b^2 ~ 0.0063 x (277.5 + 91 + 48) x 0.28 ~ 0.74, against b_L = 3. That is a ~25 %
    two-loop correction to the running of g_L (~9 % for g_4). The engine has no three-loop terms.
  - The engine's PS Yukawa and quartic betas are one loop, so Sigma's two-loop contributions there are absent: the
    S2(S)-weighted g^4 terms of the Yukawa beta (~1 % of beta_yt's gauge part, by estimate), and the content-dependent
    g^6 terms of beta_lambda_h that enter the multiple-point condition.
  - C4's W2 variant (PS gauge running at one loop) measures the loop-order sensitivity at the C4 point (sec. 1.5). Its
    shift is quoted next to the verdict (sec. 3.3).
- **Everything else is Test M's engine unchanged:** the solve at a point (the map's sec. 0.3), consistency (a)-(d)
  (mp_common.consistency), and the map's validated fit rule with the changes of sec. 1.2.

### 0.4 The threshold band (declared)

- **Labelled members** (they decide the verdict):
  - **central: M_Sigma = m_R.** Sigma is present throughout the PS region, from the matching scale (m_R) up to k_tr,
    and in the upward run Lambda -> k_tr. It is a plain content swap,
    jl_common.swap_content(SC_LRT + [('15','2','2',1)]) (content key 'LRT+S').
  - **M_Sigma = 10^15 GeV** (absolute).
  - **M_Sigma = 3 x 10^15 GeV** (absolute), at the stated perturbative-mixing limit.
- **Recorded member:** M_Sigma = 10 m_R, where m_R = exp(x[0]) is the m_R of each evaluation. It is run as a curve
  only, with no census and no label.
- **What the members probe.**
  - At fixed x, the members with M_Sigma <= Lambda (m_R, 10 m_R) give the same g_L(k_tr). They differ only through
    the refit below Lambda.
  - The map's Lambda_fit on the LRT curve is 0.96-0.99 x 10^15 GeV, so the 10^15 and 3 x 10^15 GeV members put Sigma
    above the unification scale. Where Lambda < M_Sigma (recorded per fit: the down-runs with Lambda above M_Sigma),
    their gauge fit is exactly LRT's, and Sigma acts only between M_Sigma and k_tr: through g_L(k_tr) in
    beta_lambda_h(k_tr) = 0, and through the running of the quartics from k_tr.
    - At other n, Lambda moves: the map's root at 10^15.25 had Lambda = 1.54 x 10^15 GeV. The dry null-split run of
      the 10^15 GeV member had Lambda above 10^15 GeV in 251 of its 534 down-runs at 10^16.50.
  - The referee's gauge-only lift of g_L(k_tr) at fixed x (the map's LRT solutions; ref_gauge_checks B). This is also
    the lift of the multiple-point y_t(k_tr) at fixed n_k:

    ```
    log10 k_tr         16.25    16.50    17.00    Mbar_Pl
    M_Sigma <= Lambda  +3.03%   +3.65%   +4.91%   +8.57%   (m_R and 10 m_R alike, before the refit)
    M_Sigma = 1e15     +3.01%   +3.63%   +4.90%   +8.54%
    M_Sigma = 3e15     +1.83%   +2.43%   +3.65%   +7.18%
    ```

    The one-loop lifts after the refit at 10^16.25 are +5.8 % (m_R), +3.4 % (10 m_R), +2.7 % (10^15) and +1.6 %
    (3 x 10^15 GeV).
  - Grid points below M_Sigma have Sigma absent: for the 10^15 GeV member k_tr = 10^15.00; for the 3 x 10^15 GeV member
    k_tr = 10^15.00 and 10^15.25.
  - When Lambda crosses M_Sigma inside an iteration, the derivative of the gauge residual jumps (a kink). The dry
    null-split run of the 10^15 GeV member crossed the kink in 47 % of its down-runs at 10^16.50 (251 of 534). The
    number of down-runs with Lambda above M_Sigma is recorded per point. Unsolved 10^15 GeV points that cluster where
    Lambda ~ 10^15 GeV are read in that light, and the results comment on them.
- **The threshold wrapper (R3, the new code path).** For the members with a threshold the content is LRT (the swap).
  - Every integration of pt_engine.ps_rhs uses LRT below t_Sigma = ln(M_Sigma/GeV) and LRT+Sigma above it. This holds in
    the upward run Lambda -> k_tr (pl_upper_start) and in the downward run k_tr -> matching scale (down_run).
  - An integration that straddles t_Sigma is split there. Both pieces use the engine's integrator and tolerances
    (DOP853, rtol 10^-11, atol 10^-13), and they are returned as one solution object with the interface the engine
    uses.
  - The content above t_Sigma is built exactly as swap_content builds a content (b and b_ab by ps_gauge_coeffs).
  - t_Sigma is set at the start of each down-run from that down-run's own x. The couplings are continuous at t_Sigma.
  - Without a threshold member, or when an integration lies wholly below M_Sigma, the wrapper calls the original
    integrator with the original arguments, so the results are bit-identical (K2-K5, K7 (b)).
- **The band's scope.** The verdict speaks for M_Sigma in [m_R, 3 x 10^15] GeV (sec. 5).
  - That statement interpolates between the three labelled members (10 m_R is recorded only). It rests on Sigma's lift
    decreasing monotonically with M_Sigma (the table above), and on that lift moving M_t away from the window.

### 0.5 Declared inputs (read from records completed before this protocol)

- **Targets** (engine INPUTS): M_h = 125.20 GeV (sigma 0.11) and M_t = 172.57 GeV (sigma 0.29).
- **Test M's and T4's records**, as declared in the map's sec. 0.4 (literals in pbm_common.TM), for K2-K5:
  - at Mbar_Pl = 2.435 x 10^18 GeV: n* = 1.5583386 and M_t = 173.527657 GeV;
  - W1a (k_tr/10): n* 1.4305, M_t 172.942; W1b (10 k_tr): n* 1.6412, M_t 174.249;
  - S1: M_h(n) for n = 1.00, 1.25, 1.50, 1.75, 2.00 = 143.085, 135.426, 127.149, 118.861, 110.896 GeV;
  - T4.C at M_Pl = 1.2209 x 10^19 GeV: n* = 1.620797 and M_t = 174.0194 GeV.
- **Test M's Delta' = 0.381 GeV**, its largest consistent shift that does not move k_tr. It is the floor of Delta'_kill
  (sec. 1.4).
- **The map's records** (sha256 checked at start-up):
  - `results/pbm_curve_LRT.json` (835588f39b1798a922c7418e7bc9192a5382f1c642f1f1a8a49c9a92c4b34990). Its anchor solution
    at Mbar_Pl is K7's fixed x and Yukawas, and the start of the Sigma-multiplicity homotopy (sec. 1.1, K14). Its C1
    curve is K9's input and the reference of the Sigma-removed dry runs. Its solutions at 10^16.25 and 10^15.25 (the
    inconsistent root n = 3.2025), and its record at 10^16.00, are the starts and references of K10-K11b. Its solution
    at 10^16.50 starts K13's second point.
  - `results/pbm_collect.json` (0104b7147f57ffd70111e324aeb96ad75bfc0ece632404090c3945c19fdd87ac): K9's reference
    windows, T-n and label.
  - `results/pl_Q_run.json` (5f1a9738e531ed16a2eec46741c393e1cfffdc5736a0e9c981b0aedae1246154): the sibling solution
    read by Test M's starting guess (content_guess).
- **K12's test multiplet:** a real bidoublet X = ('1','2','2',1/2), b shift (0, 1/6, 1/6). It is not Sigma.
- **The question-5 calibration** (context only): the SM's own multiple point, with mu* fitted to M_h = 125.20 GeV,
  gives M_t = 170.9 GeV (S1 sec. A8: 170.83-170.94).

### 0.6 What is known before the freeze, and the pre-freeze inventory

- **Not blind to the LRT engine.** The LRT curve (the map) is known. So are S1's drafting estimates: Sigma at m_R lowers
  1/alpha_w(Mbar_Pl) by about 8.7 at one loop, and lifts M_t by about 1-2 GeV after the M_h refit.
- **Not blind to Test LD's legs-off record** (`RESULTS_2026-09-27_testLD_covariant_majorana.md`, its S1, and LD-P's
  C-P2). It is a fit on Test M's engine with b = (-14/3, 4, 4) and the legs off: n* = 1.4906 and M_t = 178.84 GeV at
  Mbar_Pl, inconsistent, with f(k_tr) = 8.82.
  - Caveat: its b_4 equals LRT+Sigma's, but its b_L differs by 1, and part of its +5.3 GeV comes from the (10,1,3)
    normalisation of f.
  - It is the closest recorded proxy for the central member's anchor, and it points to the f-consistency failure mode
    (an inconsistent regular root; sec. 1.2's item 2 and sec. 1.6's census).
- **Blind to the decisive quantities.** Before the freeze nobody computed any M_t, M_h, n* or Q solve with Sigma in the
  content, for any member and any k_tr.
- **The inventory of every pre-freeze computation of this test:**
  1. S1's scratch (`notes/outside_dynamics_2026-09-30/S1_scratch/s1_checks.py`): the one-loop b of LRT+Sigma and the
     8.7 estimate. Gauge only; made before this protocol was drafted.
  2. A smoke test of the wrapper (`notes/test_msigma_2026-09-30/dry/msig_smoke.py`, output `msig_smoke_output.txt`).
     One pl_common.run_point at the map's anchor solution with content LRT, plain and with a null split at 10 m_R and
     at 10^15 GeV; and the pass-through of the upward run. No Sigma.
  3. `msig_controls.py`, dry runs 1-9 (`notes/test_msigma_2026-09-30/dry/msig_controls_run{1,...,9}_output.txt`).
     Runs 5 and 6 were stopped by the builder during K10 (K1-K9 had passed) to change the code; they left no record.
     Run 9 is this protocol's code.
     - With Sigma present, only K6 (the coefficients) and K7 (the gauge couplings g4, gL, gR at fixed x) were computed.
     - K12 and K14 used the bidoublet X, and K13 ran with the null multiplet in place of Sigma.
     - K12 printed X's own fixed-n effect at Mbar_Pl (n = 1.50): dM_h = +0.50 and dM_t = +0.24 GeV against LRT. A
       naive scaling by ~30 to Sigma's b_L shift is not a prediction, but the author has seen the number.
  4. `msig_run.py`, dry runs with Sigma removed (MSIG_NO_SIGMA=1; logs in the same directory), compared with the map's
     records:
     - run 1: curves for four members on grid subsets; C4 at 10^16.50;
     - run 2: the central curve on {16.50, 16.00, 15.00}; C4 at 10^16.50; collect;
     - run 3: the central curve on {16.50, 16.00}; its census at the anchor and 10^16.50; collect;
     - run 4 (the round-1 code):
       - the curves of all five members with their anchors, on {16.50, 16.00} for the central member and {16.50} for
         the others;
       - the census of the central member (the anchor, 16.50 and 16.00), of the 3 x 10^15 GeV member (the anchor and
         16.50), and of the real variant (the anchor and 16.50);
       - C4 at 10^16.50, and collect;
     - run 7 (this protocol's code; the run-4 records were made under the previous draft's prefix, and collect refused
       them, as designed):
       - the curves of all five members with their anchors, on {16.50, 18.25} for the central member and {16.50} for
         the others;
       - the census of the central member (part p1: the anchor and 18.25, stopped after its first point to exercise the
         checkpoint; part p2: 16.50), of the 3 x 10^15 GeV member (p1: the anchor; p2: 16.50), and of the real variant
         (the anchor and 16.50);
       - C4 at 10^16.50;
     - run 8: the central member's part p1 resumed from run 7's checkpoint (`--resume 7`), and collect;
     - run 9 (this protocol's code; the run-7 and run-8 records were made under the previous draft's prefix):
       - the curves of all five members with their anchors, on {16.50};
       - the census of the central and the 3 x 10^15 GeV members (p1: the anchor; p2: 16.50) and of the real variant
         (the anchor and 16.50);
       - C4 at 10^16.50, and collect.
  5. Hand arithmetic from the one-loop coefficients only (build report): the shift of the one-loop unification scale
     with Sigma; a source diff of the four copied functions against pbm_common; a scratch check of the label logic on
     the map's record (no solve); and a scratch run of K9's label cases and of the anchor and checkpoint helpers with
     mock solves (no solve, no Sigma).
  6. The round-1 referee's scratch (`notes/test_msigma_2026-09-30/referee_scratch/`):
     - ref_gauge_checks.py: an independent exact-fraction derivation of the coefficients, and gauge-only running at
       fixed x with Sigma above M_Sigma = m_R, 10 m_R, 10^15, 2, 3 and 4 x 10^15 GeV;
     - ref_split_check.py: a Sigma-free non-null split through pl_common.run_point;
     - ref_arith.py: arithmetic only.
  7. The round-2 referee's scratch (same directory): ref_r2_coverage_demo.py, the v3 label code on synthetic records
     built from the map's curve (label logic only; no solve, no Sigma). The round-3 check made no computation.

## 1. What is computed

### 1.1 C1 per member: the fitted curve

- **Members:** the three labelled members (decisive), the recorded 10 m_R member and the real variant.
- **Grid.** log10(k_tr/GeV) in {15.00, 15.25, ..., 19.50} (19 values), plus the anchor at Mbar_Pl
  (log10 k = 18.3865), which enters the windows as in the map.
- **Order (the map's).**
  1. The anchor: the fit at Mbar_Pl with n0 = 1.50, from the member's starting guess. That guess is Test M's
     content_guess for the member's content and threshold: the engine's gauge fit, with the Yukawas from the sibling.
     If that gives no fit, two further starts are tried in turn (round 2, finding 3), each only if the previous one
     gave no fit:
     - (ii) the content_guess of the Sigma-free content (LRT), as start and fallback, unless the starting guess
       already was it;
     - (iii) **the Sigma-multiplicity homotopy:** Q at (Mbar_Pl, n = 1.50) with Sigma's multiplicity 0, 0.25, 0.50,
       0.75 and 1 (times its declared multiplicity), from the map's LRT solution at Mbar_Pl, each solution starting the
       next. For a threshold member the multiplet at that multiplicity sits above M_Sigma in the wrapper. The state at
       multiplicity 1 starts the fit, and is its fallback.
     - A code failure (status 'exception') is never retried. Every attempt is recorded, and so is the use of the
       homotopy; collect prints both.
  2. Descend through 18.25, 18.00, ..., 15.00. Each fit starts from the solution and n* of the previous successful
     point: the root the rule returned (sec. 1.2), also when item 2 applied.
  3. Ascend through 18.50, ..., 19.50, starting from the anchor's solution.
  - A point that fails is recorded, and the sweep continues from the last successful solution. The fallback state of
    every Q solve is the member's starting guess.
  - If the anchor has no fit in any attempt, both sweeps start with n0 = 1.50 from the homotopy's state if it reached
    multiplicity 1, else from the starting guess. Later points continue from successes.
  - If the member's content_guess (its gauge fit) fails, the content_guess of the Sigma-free content (LRT) is the
    starting guess. This is recorded.
- **At each point** the record holds:
  - the status (sec. 1.3), n*, M_h, M_t, m_R, Lambda, the couplings at k_tr, consistency (a)-(d) and the wall time;
  - the continuation source (the point whose solution started it, and whether that point was a consistent fit);
  - for a fit: r, r^2, 45 r^2, Y15(45 deg), M_s/m_R, and M_Sigma with its position against Lambda;
  - if item 2 applied: the rule's root and the scan's genuine roots;
  - every failed solve with its last integration error, and the number of down-runs with Lambda above M_Sigma;
  - every solve in which R7's damped branch ran (n, k_tr and its outcome);
  - for a fit or a genuine root: the per-coupling perturbativity maxima (sec. 1.4, the stand-in records).
- **The domain.** The engine needs k_tr > Lambda, so a point with k_tr <= Lambda cannot be solved. It is recorded with
  the Lambda of the nearest solved point.

### 1.2 The fit at a point (the map's validated rule, with the range [0.25, 6.0] and item 2)

- **A point (k, n)** is mp_common.q_at(n, dict(k_tr=k), state, fallback) inside jl_common.swap_content(content).
  - That is pl_common.solve_Q through R7 (Test LD's damped fallback, sec. 0.2 rule 4): Q's six conditions in the six
    unknowns ln m_R, ln(Lambda/m_R), 1/alpha_U, and y_t, y_nu, f at Lambda, with M_t self-consistency.
  - The six conditions are the three SM gauge couplings at M_t, beta_lambda_h(k_tr) = 0, n(m_R) = n and
    m_nu3^min = 0.050 eV.
  - It returns M_h and M_t.
- **The rule.** It is the map's run-2 rule with two changes, frozen here:
  - **The range change.** The n range is [0.25, 6.0], where the map had [0.25, 4.0], in all three places the rule uses
    it. Sigma raises n*, and a root above 4 must not become a spurious "no fit".
  - **Item 2**, as described in step 5.

  The steps:
  1. Secant iteration from n0, with n1 = n0 - 0.02, to |M_h - 125.20| < 10^-4 GeV (at most 30 steps; iterates clipped
     to [0.25, 6.0]).
  2. If the secant fails: Test M's rule with the caller's continuation state. That is the bracket (1.30, 1.65), widened
     by 0.15 on each side up to six times; then the grid n = 0.25, 0.50, ..., 6.0 (the first sign change); brentq with
     xtol 10^-6.
  3. **Validation.** The result is a fit only if |M_h(n*) - 125.20| < 10^-3 GeV.
  4. Otherwise, **the scan**: n = 0.25, 0.30, ..., 6.00 (step 0.05), outward in both directions from the scan value
     nearest n0. Each solve continues from the previous one. A direction stops after three consecutive failed solves.
     - A genuine bracket is a pair of adjacent solved scan points with a sign change of M_h - 125.20 and the same sign
       of lambda_s at the removal scale, so no pole of the tree Schur complement lies in between.
     - It is refined by brentq (xtol 10^-7). The root is kept if |M_h - 125.20| < 10^-3 GeV and the continuity check
       holds: |M_h(n* +- 10^-4) - 125.20| < 0.1 GeV.
     - Among genuine roots a consistent one is preferred, then the one nearest n0.
  5. **Item 2 (option (a) of round 1).** It applies at every grid point and at the anchor, for every member and the
     real variant, and in C4's refits.
     - If step 3 validates a root that is inconsistent, the scan of step 4 is applied at that point anyway, and its
       genuine roots are recorded (n, M_h, M_t, consistency with the failing conditions, f(k_tr), f(m_R), r, 45 r^2,
       Y15(45 deg), M_s/m_R and the perturbativity maxima).
     - The curve keeps the rule's root, and the continuation starts from it, as in the map.
     - The recorded roots count through the root set and the census rule (secs. 1.4, 3.1), never through the curve.
- **Code.** The rule is implemented by the copies of pbm_common's four functions in `msig_common.py` (sec. 0.2 rule 3).
  With the range set back to 4.0 and item 2 off, they reproduce pbm_common exactly (K10).
- **Consistency** is mp_common.consistency, Test M's (a)-(d):
  - (a) solved, with f in (0, sqrt(4 pi)) at k_tr and at m_R;
  - (b) perturbative on [M_t, k_tr];
  - (c) lambda_h >= 0 on [m_R, k_tr);
  - (d) lambda_s > 0 at the removal scale.

### 1.3 The status of a point

- **fit:** the rule returned a validated genuine root with M_h = 125.20 GeV. It is consistent or inconsistent, and only
  consistent fits enter the curve's windows.
- **no fit:** at least one point of the scan was solved, but no genuine root exists. The largest M_h, and the M_h
  closest to 125.20, over the scan's consistent points are recorded.
- **no fit (above range):** a no-fit point whose highest solved consistent scan point lies within 0.15 of n = 6.0
  (n >= 5.85) with M_h still above 125.20 GeV, while every scan point above it failed. Its root lies beyond the range,
  or in the failed stretch at its top, where 45 r^2 >= 3 and the truncation has failed. The highest solved consistent n
  and its M_h are recorded at every no-fit point and every census point. The same flag is set on a census point.
- **unsolved:** no point of the rule's scan was solved.
- **exception:** an exception escaped the rule, or the census at that point. This is a code failure (rule 0.2.6), and
  so is a failed solve that recorded a code-type exception (rule 0.2.6; round 3, point b).
- **Coverage** (round 2, finding 2; it enters the cap and the neighbour rule of sec. 3.1).
  - A census point is **explored** if its census solved at least 58 of its 116 scan points (50 %) and left no
    unresolved bracket. A root is found only between two adjacent solved scan points, so a thin scan cannot show
    absence.
  - An **unresolved bracket** is a root located but not refined: an unsolved stretch of scan points whose solved
    neighbours have opposite signs of M_h - 125.20 and the same sign of lambda_s at removal; a genuine bracket whose
    brentq failed; or one rejected as not valid (brentq converged, but |M_h - 125.20| >= 10^-3 GeV or the continuity
    check failed: a sign change the census could not refine; round 3, point a).
  - A grid point in 15.25-18.25 is **unexplored** if its census is missing, raised, or did not explore it, whatever
    its curve status (fit, no fit or unsolved). Unexplored points count toward the cap.
  - A member without a census (the 10 m_R member) counts its curve's unsolved points in 15.25-18.25 instead. So does
    the real variant outside its two census points, which is its census by design (sec. 1.6).
  - Unsolved points outside 15.25-18.25 (15.00, and 18.50-19.50) are recorded but not counted.
  - Each census point's solved count, unsolved n-intervals and unresolved brackets are recorded and printed.
  - For every failed solve, the last integration error is recorded (R5, R6).

### 1.4 Per member: windows, the kill window, the root set and the miss

- **W_exp** (the target side, the map's sec. 1.5) uses only consistent C1 points (grid and anchor), with linear
  interpolation of M_t in log10 k: W_exp = {k : |M_t - 172.57| <= 0.58 GeV}.
  - A window is the set of intervals of consecutive consistent points on which the condition holds, with interpolated
    edges.
  - An edge set by the domain boundary (15.00 or 19.50), by an unsolved or no-fit point or by an inconsistent point is
    reported as such, and the width is then a lower bound.
- **The kill window** (the absence side): |M_t - 172.57| <= 0.58 + Delta'_kill.
  - Delta'_kill = max(0.381, Delta'_t of C4 at the central member's C4 point). If C4 is not run, or has no consistent
    refitted variant, Delta'_kill = 0.381.
  - The curve's own kill window is recorded with the same interval rules.
- **The root set.** Every consistent genuine root at every point of the member: the curve's fits, item 2's recorded
  roots, and the census roots (sec. 1.6). NO TARGET is a statement about this set.
  - The set is complete (curve plus census) only at the census points: the anchor and 15.25-18.25. At 15.00 and
    18.50-19.50 it holds the curve's fits and item 2's roots only. So NO TARGET means: no consistent root at the census
    points, and none on the curve elsewhere.
- **The miss:** min over the consistent roots of |M_t - 172.57| - 0.58, with the root that attains it. It is printed
  next to the verdict.
- **The stand-in records** (round 2, finding 5; they qualify CLOSED, sec. 3.2). Every genuine root, consistent or not,
  with |M_t - 172.57| inside the kill window, with its failing conditions (a)-(d), f(k_tr), f(m_R) and the
  per-coupling perturbativity maxima (y_t, y_nu and f on the PS region, |lambda| on the PS and SM regions, and y_t on
  the SM region, sampled as the engine's diagnostics sample them).
  - Such a root **fails only through f**, the coupling of the singlet stand-in f s N N/2, if it fails (a), or (b)
    with f(k_tr) >= sqrt(4 pi) and every other coupling perturbative, or both, and satisfies (c) and (d).
- **Also:**
  - **M_t,min** along the curve: the least M_t over the consistent points. Also recorded: the vertex of the three-point
    parabola in log10 k through it and its two neighbours, when both are consistent. The vertex enters the label
    (sec. 3.1, rule 7).
  - **The n* range:** the least and the largest n* over the consistent fits; and T-n = n*(W_exp) by interpolation, as in
    the map.
  - **The fit at Mbar_Pl** (the anchor): n*, M_t and consistency.
  - **The truncation indicators** (caveat C-r): 45 r^2, Y15(45 deg) and M_s/m_R at the consistent curve points in W_exp,
    at M_t,min, and at every root that fires the census rule.
  - The no-fit points above range; item 2's events; the down-runs with Lambda above M_Sigma; the unsolved points with
    the Lambda of the nearest solved point.

### 1.5 C4 at the central member's C4 point (it sets Delta'_kill)

- **The C4 point:** the consistent central C1 grid point of least M_t. If the central curve has no consistent grid
  point, the anchor (at k = Mbar_Pl exactly), provided it is a fit. Otherwise C4 is not run, and Delta'_kill = 0.381.
  - It is not the census's closest approach, which uses the least |M_t - 172.57|.
  - The C4 record stores the run number of the central curve it was made from. collect requires it to equal the run of
    the central curve that collect reads (sec. 3.3).
- **Variants:** Test M's variants that do not move k_tr: W2, W5, W6a, W6b, W7a, W7b and W8 on LRT+Sigma; W10 on
  LR0+Sigma; W11 on LR+Sigma.
  - Each is taken (i) at fixed (k, n*) and (ii) refitted by the rule of sec. 1.2. The LRT+Sigma variants start from
    that point's solution, W10 and W11 from their own content_guess.
- **Reported:**
  - Delta'_t, the largest |shift| of the refitted M_t over consistent variants, which enters Delta'_kill;
  - Delta'_h and Delta'_t at the fixed point;
  - W2's shift, for caveat C-2L.

### 1.6 The census

- **Where.**
  - For each labelled member: at the anchor and at the 13 grid points 15.25, 15.50, ..., 18.25, unsolved and no-fit
    points included.
  - For the real variant: at the anchor and at its closest approach. That is the consistent grid point with the least
    |M_t - 172.57|; if there is none, the grid point with the least |M_h - 125.20| over consistent scan points.
- **What.** The full scan over [0.25, 6.0]: n = 0.25, 0.30, ..., 6.00 (step 0.05), outward in both directions from n0,
  with each solve continuing from the previous successful one.
  - Unlike the fit rule's scan, every scan point is attempted: there is no stop after failures.
  - Every bracket (the criterion of sec. 1.2) is refined by brentq and validated as in sec. 1.2.
  - Recorded for every genuine root: n, M_h, M_t, consistency (a)-(d) with the failing conditions, f(k_tr), f(m_R),
    lambda_s at removal, M_s/m_R, r, r^2, 45 r^2, Y15(45 deg) and the perturbativity maxima (sec. 1.4).
  - Recorded for the point: the rejected brackets, the failed solves, the damped solves (R7), the coverage (the solved
    count, the unsolved n-intervals, the unresolved brackets, explored or not; sec. 1.3), the highest solved consistent
    scan point, and whether the scan ended above range.
- **Start.** The curve's solution at that point, if it is a fit. Otherwise the nearest solved curve point (a fit,
  consistent or not, the anchor included; the lower log10 k on a tie). Otherwise the member's starting guess
  (n0 = 1.50). The fallback state is the member's starting guess. The anchor's census runs at k = Mbar_Pl exactly, as
  the curve's anchor does.
- **Job layout.** `census <member> p1` covers the anchor and 18.25-17.00, and `census <member> p2` covers 16.75-15.25:
  two processes per labelled member, in parallel, each after its member's curve. The real variant has one part (`all`).
- A census point that raises is a code failure (rule 0.2.6).
- **Checkpoints** (round 2, finding 10). Each census process appends every finished census point to its checkpoint
  (sec. 0.2 rule 2), flushed to disk.
  - After a crash, `census <member> <part> --run N --resume R` (a new run number N, with its own controls record) takes
    the points finished in the checkpoint of run R and computes the rest. The member, part, plan, curve run, prefix,
    mode and switches must match, or the job aborts. A torn last line is dropped and noted.
  - Resuming is a recorded deviation (rule 0.2.6). collect prints it next to the verdict, with the checkpoint's code
    hashes in its source check (sec. 3.3).
  - A point that raised stays a code failure; it is not recomputed by a resume.

### 1.7 Recorded outputs (no label depends on them)

- **The 10 m_R member:** its curve, windows, M_t,min and n* range, and a label from its curve alone. It has no census,
  so its NO TARGET would be a curve statement only.
- **R-real: the real Sigma** ('15','2','2',1/2) at the central threshold (content key 'LRT+Sr'; the b shift halved):
  its curve and two-point census, with a recorded label.
  - Why it gets no label: a real (15,2,2) ties its up- and down-type vevs. Its contribution to m_b then equals in size
    its Clebsch-weighted contribution to m_t (~ r m_t), far above m_b at m_R, which would need a cancellation against
    Phi's down-type entry. The complex Sigma is the natural carrier.
- **Per member:**
  - the label from the map's rule on the curve alone (no-fit points counted in the cap), for comparison;
  - the points whose continuation started from an inconsistent fit.

## 2. Controls

- **K1.** The prefix hash, the five module hashes and the three input records. Every script's own sha256 is printed.
- **K2-K5: the map's controls through the new code path, with Sigma removed.** They use the member "K-pass": content LRT
  through the wrapper with M_Sigma = 10^30 GeV, above every scale, which must equal content LRT. The fits use the rule
  of sec. 1.2 (range [0.25, 6.0], item 2).
  - K2: the fit at Mbar_Pl from content_guess with n0 = 1.50 reproduces Test M's central fit: n* to 10^-5 and M_t to
    10^-3 GeV.
  - K3: fits at Mbar_Pl/10 and 10 Mbar_Pl reproduce W1a and W1b: n* to 10^-3 and M_t to 10^-2 GeV.
  - K4: a fit at M_Pl reproduces T4.C: n* to 10^-3 and M_t to 10^-2 GeV.
  - K5: solves at Mbar_Pl with n = 1.00, 1.25, 1.50, 1.75, 2.00 reproduce Test M's S1 M_h values to 10^-2 GeV.
- **K6.** b and b_ab from pt_engine.ps_gauge_coeffs against the hand values of sec. 0.3 (exact fractions), to 10^-12:
  - for LRT, LRT+Sigma (complex) and LRT+Sigma (real: the Sigma shift halved);
  - the Sigma shift of LR0 and LR (for C4);
  - b_L = b_R and the L-R symmetry of b_ab; and swap_content builds the same coefficients.
- **K7: gauge running only. No M_t, M_h, n* or Q solve with Sigma present.**
  - Setting: the fixed x and the Yukawas at Lambda of the map's anchor record, for k_tr = Mbar_Pl and 10^16.25 GeV. The
    run goes through the production code: pl_upper_start for the upward run, and pt_engine.integrate for the downward
    run, with the quartics frozen.
  - Compared: g4, gL and gR at k_tr and at up to 12 scales between k_tr and m_R (including 10^15 GeV +- 10^-6 and
    10 m_R +- 10^-6 in ln mu), to 10^-9.
  - (a) The wrapper with M_Sigma below the matching scale (0.5 m_R; 10^10 GeV) equals the plain content swap LRT+Sigma.
  - (b) The wrapper with M_Sigma above k_tr (10^8 m_R; 10^30 GeV) equals content LRT.
  - (c) The wrapper at 10 m_R and 10^15 GeV equals an independent hand split: the engine's original integrator on
    ps_rhs, with explicitly built parameters.
  - (d) With one-loop PS gauge running, (a)-(c) and the two plain contents equal the analytic running
    1/g^2(t) = 1/g_U^2 - 2 K1 int_{ln Lambda}^{t} b(t') dt', with the step in b at M_Sigma.
  - (e) t_Sigma = ln m_R + ln 10 for the relative threshold, and the joined solution is continuous at t_Sigma.
- **K8: the split through full Q solves, with no Sigma.** A null multiplet (the same b and b_ab above and below), with
  the split at 10 m_R and at 10^15 GeV:
  - at (Mbar_Pl, n = 1.50), from K2's solution: M_h and M_t equal K-pass's to 10^-6 GeV; the split happened; and the
    last down-run's t_Sigma equals ln(10 m_R) at the solution's m_R (respectively ln 10^15);
  - the fit at Mbar_Pl from content_guess with n0 = 1.50 meets K2's tolerances.
- **K9: the collect code and the label rules.**
  - Applied to the map's C1 record, it reproduces the map's collect record:
    - the statuses: 15.00 unsolved; 15.25 fit, inconsistent; 15.50-16.00 no fit; the rest consistent fits; 15.00 is
      not counted toward the cap;
    - W_exp, and the kill window at Delta'_kill = 0.381 against the map's W_th (edges to 10^-12, and their reasons);
    - T-n, and the label TARGET (edge-limited);
    - M_t,min at 10^16.50, with the parabola's vertex near 10^16.57 and 172.66 GeV (the map's stated values).
  - On synthetic records (the map's curve lifted by 0.7-3.0 GeV, with points marked unsolved, failed or inconsistent,
    and synthetic censuses, census scans or item-2 roots), each case must give the expected label:
    - the kill window and Delta'_kill: robust at a miss of 0.514 GeV, marginal at 0.214, and marginal at 0.514 with
      Delta'_kill = 0.6;
    - the root set: a census root in W_exp gives TARGET (census); one in the kill window only gives marginal; an
      inconsistent one changes nothing; an item-2 root in W_exp gives TARGET (census);
    - the precedence and the cap: more than 4 unsolved points with an in-window curve point give a target label; with
      a census root, TARGET (census); with nothing else, INCONCLUSIVE; unsolved points outside 15.25-18.25 do not
      count;
    - code failures, in the curve or in the census, give INCONCLUSIVE; failed controls give INCONCLUSIVE;
    - the miss values;
    - coverage and the cap (round 2): five unsolved points whose census solved 0, 0, 0, 0 and 10 of 116 scan points
      give INCONCLUSIVE, and 58 of 116 at the fifth explores it (NO TARGET (robust)); five unexplored fits count;
      an unsolved stretch across M_h = 125.20, or a bracket whose brentq failed, leaves a point unexplored;
    - the neighbour rule: 10^16.25 unexplored (57 of 116 solved) next to the closest root gives marginal, 58 of 116
      robust; 10^15.25 unexplored, far from the window, stays robust;
    - the round-2 referee's demonstration (ref_r2_coverage_demo): the curve lifted by 0.8 GeV is marginal (miss
      +0.314 GeV); with 16.25-17.00 thinly explored (3 of 116 solved) it is INCONCLUSIVE with the census as the referee
      built it (four points), and marginal through the neighbour rule when the other census points are explored (miss
      +0.527 GeV);
    - the parabola vertex: inside the kill window with every grid point outside gives marginal, outside gives robust;
    - the real variant's two-point census: outside it the curve decides (robust for the curve lifted by 1.0 GeV); the
      same two points as the census of a labelled member leave 12 points unexplored (INCONCLUSIVE);
    - the status "no fit (above range)" under the revised rule (the top consistent n at 6.00, or at 5.85 with every
      point above failed: flagged; a solved point above it, a top at 5.80, or M_h below 125.20: not flagged);
    - the stand-in records and the qualification: a root failing (a), or (b) with f(k_tr) >= sqrt(4 pi) and the other
      couplings perturbative, fails only through f; (b) with f(k_tr) < sqrt(4 pi), another coupling above its bound,
      missing maxima, a failure of (c), or a consistent root does not; a member with consistent roots in the kill
      window blocks the qualification; no root in the kill window gives none;
    - K13's pass logic: two agreeing pairs pass; a difference of 10^-4 GeV, a missing split or a different consistency
      fails; a pair with a non-converged solve is not evaluable and passes; no evaluable pair gives NOT EVALUABLE
      (solver), which passes; one not evaluable and one disagreeing pair fails;
    - round 3, point a: a bracket rejected as not valid leaves 10^16.75 unexplored (marginal through the neighbour
      rule);
    - round 3, point b: a TypeError, a KeyError (an old-style record), a TypeError raised by the solve itself, an
      AttributeError in the census, a code-type failed solve beyond the capped list (the uncapped counter), and a code
      failure in C4 each give INCONCLUSIVE, also over a curve with a target; a ValueError (the engine's domain error)
      changes nothing; in K13's logic, a code-type exception in a failed solve fails K13 whether or not the solves
      converged, while a non-converged solve with a ValueError only is not evaluable; the qualifier's member lists;
    - and the verdict rule of sec. 3.2 on a truth table of label combinations.
- **K10: the copied fit rule.** With the range set back to 4.0 and item 2 off, the copies of sec. 1.2 reproduce
  pbm_common's fit_nstar exactly, content LRT, no Sigma:
  - at the map's anchor (Mbar_Pl, n0 = 1.50, from content_guess);
  - at the scan point 10^16.00, from the map's 10^16.25 solution with n0 = its n*.
  - The records are compared field by field, floats bit for bit, ignoring the timing fields and the added record
    fields (y_t(m_R), M_s/m_R, the perturbativity maxima). The 10^16.00 result must also reproduce the map's record:
    no fit, the same largest consistent M_h (to 10^-6 GeV) and the same number of solved scan points.
- **K11: item 2 exercised, no Sigma.** The production fit (range [0.25, 6.0], item 2 on) at 10^15.25 (content LRT,
  member K-pass), from the map's inconsistent root there (n = 3.2025) with n0 = 3.2025. The rule must return that root
  (to 10^-4 in n), validated and inconsistent, so item 2 applies. The curve must keep it, the scan's genuine roots must
  be recorded, and the continuation state must be the rule root's.
- **K11b: item 2 at a forced inconsistent anchor, no Sigma.** At the LRT anchor (Mbar_Pl, n0 = 1.50, from
  content_guess), the rule's record is marked inconsistent for this control only; the scan range is [0.25, 2.0].
  - The curve must keep the rule's root (n* = 1.5583386, to 10^-6).
  - The scan's two consistent roots (n = 0.7028 and 1.5583) must be recorded.
  - The continuation state must be the rule root's.
- **K12: a non-null split through full Q solves, no Sigma.** With the bidoublet X at (Mbar_Pl, n = 1.50):
  - the threshold (rel, 1 + 10^-6) must equal the plain swap LRT+X;
  - the threshold (abs, Mbar_Pl (1 - 10^-6)) must equal content LRT;
  - both to 10^-5 GeV in M_h and M_t, with the split having happened and the same consistency.
- **K13: the same two limits with Sigma, after the freeze** (revised in round 2, finding 1). In the real controls run,
  with n = 1.50, at Mbar_Pl and at 10^16.50 GeV (where Sigma's effect is about 40 % smaller):
  - The plain swap LRT+Sigma starts from the member's starting guess with its declared LRT fallback (sec. 1.1). Its
    fallback state is K2's LRT solution at Mbar_Pl, and the map's LRT solution at 10^16.50.
  - (rel, 1 + 10^-6) with Sigma must equal the plain swap LRT+Sigma.
  - (abs, k (1 - 10^-6)) with Sigma must equal content LRT: K8's reference at Mbar_Pl, and a K-pass solve from the
    map's solution at 10^16.50.
  - A pair agrees if both solves converged, M_h and M_t differ by at most 10^-5 GeV, the limit's split happened, and
    the consistency is the same.
  - **K13 fails only if a pair converged on both sides and disagrees, or if a pair's solves recorded a code-type
    exception in a failed solve** (a code failure; rule 0.2.6, round 3, point b). A pair with a solve that did not
    converge otherwise is "not evaluable (solver)", a solver outcome, not a machinery fault (K7, K8 and K12 vouch for
    the split). K13 then passes the gate, and its status (PASS, "PASS (not evaluable: ...)" or "NOT EVALUABLE
    (solver)") is printed next to the verdict. K9 checks this pass logic on synthetic records.
  - These are fixed-n solves with Sigma, computed after the freeze, and they exercise the heavy members' exact code
    path with Sigma present. They are the controls' only Q solves with Sigma. K13 gates the decisive jobs.
  - In a dry run the same code runs with the null multiplet in place of Sigma.
- **K14: R7 and the homotopy path, no Sigma** (round 2, finding 3).
  - At the LRT anchor (Mbar_Pl, n = 1.50; member K-pass, from K2's solution, as K8's reference), Test M's solve_Q is
    made to fail on its first call (this control only; restored afterwards, which is checked). R7's damped branch must
    converge and reproduce K8's undamped reference to 10^-6 GeV in M_h and M_t, with the same consistency, and the
    damped run must be recorded.
  - The Sigma-multiplicity homotopy of sec. 1.1, run with the bidoublet X in place of Sigma, must reach multiplicity 1
    and reproduce the direct solves at (Mbar_Pl, n = 1.50) to 10^-5 GeV: X throughout (the plain swap LRT+X, K12's
    solve), and X above 10^15 GeV (the threshold wrapper; a direct solve from K2's solution).
- **Failure rule.** A failed control makes the run BROKEN: every label, and the verdict, is INCONCLUSIVE.

## 3. Labels and verdict

### 3.1 Labels per member (the first rule that applies)

1. **INCONCLUSIVE** if a control fails, or if a code failure occurred in the member's curve or census (for the central
   member, also in C4), unless it was repaired and the repair recorded as a deviation. A code failure is the status
   'exception', or a failed solve that recorded a code-type exception (rule 0.2.6).
2. **TARGET** or **TARGET (edge-limited)** if W_exp on the curve is non-empty, whatever the unsolved count.
   - TARGET if at least one interval has both edges set by the M_t condition. TARGET (edge-limited) otherwise: every
     interval has an edge set by the domain boundary, by an unsolved or no-fit point, or by an inconsistent point.
3. **TARGET (census)** if a consistent root of the census or of item 2 has |M_t - 172.57| <= 0.58 GeV at a point whose
   curve entry is not in W_exp (not a consistent fit with |M_t - 172.57| <= 0.58 GeV), whatever the unsolved count.
4. **INCONCLUSIVE** if there is no target and more than 4 grid points in 15.25-18.25 are unexplored (sec. 1.3). The
   cap turns only NO TARGET into INCONCLUSIVE.
5. **NO TARGET (marginal)** if no consistent root (curve, item 2 or census) lies in W_exp, but one lies in the kill
   window.
6. **NO TARGET (marginal)** if an unexplored point (sec. 1.3) has, within +-0.25 in log10 k (itself included), a
   consistent root with |M_t - 172.57| <= 0.58 + 2 Delta'_kill: **the neighbour rule** (round 2, finding 2). It lets an
   unexplored point far from the window (e.g. near the domain edge) pass.
7. **NO TARGET (marginal)** if the vertex of the M_t,min parabola (sec. 1.4) lies in the kill window, although every
   grid point lies outside it (round 2, finding 9).
8. **NO TARGET (robust)** otherwise: no consistent root lies in the kill window (at the census points, or on the curve
   elsewhere), no unexplored point lies next to a root within 0.58 + 2 Delta'_kill, and the parabola vertex lies outside
   the kill window.

The same rules give the recorded label of the 10 m_R member and of the real variant, which play no part in the verdict.

### 3.2 The verdict (the first rule that applies; "a target" = TARGET, TARGET (edge-limited) or TARGET (census))

1. **INCONCLUSIVE** if a control fails (BROKEN), or if the central member is INCONCLUSIVE.
2. **SURVIVES** if the central member has a target.
3. **SURVIVES-HEAVY-SIGMA-ONLY** if the central member is NO TARGET (robust or marginal) and the 10^15 or the
   3 x 10^15 GeV member has a target. The member or members with a target (the needed M_Sigma) are recorded.
4. **CLOSED** if every labelled member is NO TARGET (robust).
5. **CLOSED (MARGINAL)** if every labelled member is NO TARGET, and some are only marginal.
6. **INCONCLUSIVE** in the remaining case: the central member is NO TARGET, no member has a target, and a heavy member
   is INCONCLUSIVE.

**The stand-in qualification** (round 2, finding 5). CLOSED and CLOSED (MARGINAL) are qualified as
**stand-in-limited** if the labelled members have at least one genuine root in the kill window, and every such root of
every labelled member fails only through f (sec. 1.4). A member with no root in the kill window does not block the
qualification; a consistent root in the kill window (a marginal member) does. The qualification is printed with the
verdict (sec. 5). The qualifier line names the members whose kill-window roots are all f-only, and those with none
(round 3, point c), so a qualified closure whose central member, say, has no root near the window is visible as
such; the per-member counts are printed below it.

### 3.3 The verdict line

- The verdict with its stand-in qualification (naming the members whose kill-window roots are all f-only, and those
  with none), Delta'_kill with its source, and K13's status.
- For each member:
  - its label and the label's reason;
  - the miss (min |M_t - 172.57| - 0.58 over consistent roots) and the root that attains it;
  - W_exp and the kill window (edges and their reasons);
  - M_t,min (grid value and parabola), the n* range and the fit at Mbar_Pl, with the anchor's start (and whether the
    homotopy was used);
  - each census point's coverage, the unexplored points, the neighbour rule's hits and the vertex flag;
  - next to the verdict, the anchor's census coverage, which enters neither the cap nor the neighbour rule (round 3,
    point d);
  - its code failures (sec. 3.1, rule 1), and the count of code-type exceptions in solves that q_at's fallback start
    then solved (recorded only; they are not failed solves);
  - the stand-in records: every genuine root in the kill window with its failing conditions, f(k_tr) and f(m_R);
  - the truncation indicators in W_exp and at M_t,min;
  - the roots that fire the census rule, with their M_s/m_R;
  - the no-fit points above range (sec. 5), and the points where item 2 applied.
- Then the caveats, next to the verdict:
  - C-2L, with C4's W2 shift;
  - C-q;
  - C-r;
  - the scope of CLOSED (sec. 5).
- And the context of question 5: the SM's own multiple point, M_t = 170.9 GeV.
- collect also checks that every record it reads was made by the same msig_common.py and msig_run.py as itself (a
  resumed census's checkpoint included). Any mix is printed and recorded as a deviation, and so is every resumed census.
- collect requires the C4 record's central curve run to equal the run of the central curve it reads (round 2,
  finding 4), and prints both. In a real run a mismatch makes the verdict INCOMPLETE.

## 4. Stated priors (the author's, before any computation)

- **The central member:** NO TARGET (robust) 55 %, NO TARGET (marginal) 10 %, a target 22 %, INCONCLUSIVE 13 %.
- **The verdict:** CLOSED 40 %, CLOSED (MARGINAL) 14 %, SURVIVES 22 %, SURVIVES-HEAVY-SIGMA-ONLY 12 %,
  INCONCLUSIVE 12 %.
- **The qualification:** P(stand-in-limited | CLOSED or CLOSED (MARGINAL)) = 50 %.
- Revised by the author in round 2. The round-2 referee had flagged the round-1 numbers for consistency: they implied
  P(both heavy members robust | central robust) ~ 0.83, against the round-1 estimate of +0.15-0.45 GeV for the
  3 x 10^15 GeV member against 0.38-0.49 GeV of headroom. The new numbers imply about 0.73.
- **Basis:**
  - S1's drafting estimate: Sigma at m_R lowers 1/alpha_w(Mbar_Pl) by 8.7, and after the M_h refit lifts M_t by about
    1-2 GeV, against 0.49 GeV of headroom (173.15 - 172.66);
  - Test LD's legs-off proxy (sec. 0.6): M_t = 178.84 GeV at Mbar_Pl, inconsistent, with f(k_tr) = 8.82.

## 5. What each outcome means (stated in advance)

- **CLOSED.** The fit does not survive Sigma's gauge running for M_Sigma in [m_R, 3 x 10^15] GeV (an interpolation
  between the three labelled members, sec. 0.4).
  - With this engine, the multiple-point-plus-parity route has no consistent root within the engine's own spread of
    M_t = 172.57 GeV once the content includes the Sigma that its n needs: no consistent root at the census points,
    and none on the curve elsewhere (sec. 1.4).
  - It is recorded as "magnitudes = the SM's own near-criticality +- 2 GeV" (S1 sec. E), and the MPP line stops at this
    level of the engine.
  - Caveat C-r applies: the Yukawa and mixing effects are an unquantified systematic of either sign, larger for the
    heavy members.
  - Stage b (the singlet-fermion completion of the Majorana stand-in) is not tested. It is not needed once CLOSED,
    unless the kill is stand-in-limited; then Stage b is the next test.
- **Stand-in-limited** (a qualification of CLOSED or CLOSED (MARGINAL), sec. 3.2). Every genuine root near the window
  fails only through f, the coupling of the singlet stand-in f s N N/2, which Stage b replaces: the singlet-fermion
  completion changes how M_N and the lambda_s boost arise. The closure is then a closure of the stand-in, and Stage b
  is exactly the test that could reopen it.
- **CLOSED (MARGINAL).** Every labelled member misses at 2 sigma experimental, but at least one lies within the
  engine's own spread. It does not stop the line by itself. The misses are quoted.
- **SURVIVES.** Option 1 keeps its one success in a content that realises n.
  - Stage b and Test BAU-L decide the rest. No principle search for k_tr comes before them.
  - It is weakened by caveat C-q (an extra instability of the truncated model). C-r can move it either way, and
    C-2L's W2 shift qualifies it.
  - A target found only by the census (TARGET (census)) is a target at an isolated root that the curve's continuation
    did not follow.
- **SURVIVES-HEAVY-SIGMA-ONLY.** The fit needs Sigma near the perturbative-mixing limit (10^15 or 3 x 10^15 GeV).
  - That is where caveat C-r is largest (Y15 ~ 3/lambda').
  - The needed M_Sigma is recorded. Stage b inherits the heavy-Sigma condition.
- **INCONCLUSIVE.** This engine does not decide the closure. The reason (a control, a code failure, or unexplored
  points) is recorded, and no conclusion about the route is drawn.
- **K13 not evaluable (solver).** The verdict stands. The split machinery with Sigma is then vouched for by K7 (gauge
  running with Sigma), K8 (null split) and K12 (a non-null split) only, and this is printed next to the verdict.
- **Points above range.** A NO TARGET that rests on "no fit (above range)" points means "only with n* > 6" there. At
  such n the truncation has failed (45 r^2 >= 3).
- **In every case:**
  - the result is a statement about Test M's engine with the truncation of sec. 0.3;
  - a pass within about 2 GeV of the SM's own multiple point (170.9 GeV) is weak evidence (question 5);
  - habit B holds: a failure is not answered with a new admixture, carrier or threshold.

## 6. Scripts, outputs, order and budget

- **Order.**
  1. `python msig_controls.py --run N` -> msig_controls_runN_output.txt, msig_controls.json, msig_controls_runN.json.
     K13 runs with Sigma here, after the freeze.
  2. `python msig_run.py curve <member> --run N` for central, m1e15, m3e15, m10 and real: five independent processes,
     which may run in parallel.
  3. The census and C4. They may run in parallel, each after its member's curve:
     - `python msig_run.py census <member> p1 --run N` and `... p2 --run N` for central, m1e15 and m3e15;
     - `python msig_run.py census real all --run N`;
     - `python msig_run.py c4 --run N`, after the central curve.

     That is seven census processes and C4. Each census process keeps its checkpoint. After a crash, the missing points
     are computed by `python msig_run.py census <member> <part> --run M --resume N` under a new run number M, after
     `python msig_controls.py --run M` (sec. 1.6; a recorded deviation).
  4. `python msig_run.py collect --run N` -> msig_collect.json and msig_collect_runN.json: the labels and the verdict.
     In a real run collect requires the curve and the complete census of every labelled member, and the C4 record made
     from the central curve it reads. Without them the verdict is not given (INCOMPLETE).
- **Budget** (measured in the dry runs of sec. 0.6, on a moderately loaded and on a saturated CPU):
  - the controls: about 13-50 min (K10 7-21 min, K11 2-11 min, K11b 2-9 min, K12 and K13 under a minute each, K14
    about 2 min). The upper values are dry runs 7-8: two control runs side by side next to another session's
    8-process job;
  - a secant fit: 6-27 s;
  - a point that needs the scan over [0.25, 6.0] (116 points): about 6-12 min;
  - one curve: about 35-65 min with the map's pattern of points, and 2-4 h if every point needs the scan;
  - a census point: 7-10 min when most scan points solve on a lightly loaded machine, and 14-26 min on a saturated one
    (dry run 4); 29-35 min with six of this test's processes in parallel (dry run 7);
  - **R7's slow damped iterations.** R7 costs nothing where Test M's solve converges. A hard failure costs one more
    solve. A solve that fails by oscillating M_t has already made up to 30 undamped iterations, and the damped branch
    adds up to 80; mp_common.q_at then repeats the attempt from the fallback state. Such a solve can cost ~40 times a
    normal one. K14's damped branch converged in 18 steps (25 s against 8 s undamped, loaded); in K11's scan at
    10^15.25 it ran 6 times beyond the solvable region, each ending after 1-2 steps.
  - A census point where the solves fail therefore costs up to ~2 h (hard failures; ~4 h saturated), and many hours
    if they oscillate (116 x ~40 normal solves, ~6-20 h, at worst). A census part: about 1-3 h typically, 7-14 h if a
    few points fail hard, and more with oscillations; the checkpoints keep every finished point.
  - C4: about 10-60 min; collect: seconds.
  - Wall time: the controls, then five curves in parallel, then seven census processes and C4 in parallel. That is
    about 3-5 h typically, 10-15 h if some census points fail hard, and more if many solves oscillate. Avoid running
    it next to other CPU-heavy sessions.

(Results follow below; nothing above this line was edited after the run.)

## Results (run 1, 1 October 2026)

### Verdict under the frozen rules

**SURVIVES: the central member (M_Sigma = m_R) has a target, TARGET (edge-limited). Both heavy members (M_Sigma = 1e15 and
3e15 GeV) have one too, TARGET (edge-limited); so do the recorded members (10 m_R, real Sigma). K13 PASS;
Delta'_kill = 0.381 GeV.** The verdict block printed by collect is reproduced below.

- The run: controls K1-K14 ALL PASS (msig_controls run 1, 02:48-03:39, K13 with Sigma included); five curves in parallel
  (03:39-06:10); seven census processes and C4 (06:10-10:29); collect (10:29). No code failure, no unexplored point in
  the cap range, the anchor census of every labelled member 116 of 116 scan points solved. No code or text above the
  marker changed after the freeze (prefix sha256 49656730...934d, frozen 2026-10-01 02:48); no deviations.
- **Central member (Sigma throughout the PS region).**
  - W_exp = [10^15.25, 10^16.53] GeV: the lower edge is set by the point below (10^15.00, unsolved, because it lies below
    the unification scale, Lambda = 1.17e15 GeV with Sigma), so the label is edge-limited; the upper edge is set by the
    M_t condition. Kill window [10^15.25, 10^16.84].
  - M_t on the curve: 172.30 (10^15.25), 172.29 (10^15.50), 172.42 (10^15.75), 172.61 (10^16.00), 172.85, 173.11
    (10^16.50) GeV. M_t,min = 172.29 GeV at 10^15.50 (three-point parabola 172.28 at 10^15.39). The curve crosses the
    measured 172.57 GeV between 10^15.75 and 10^16.00.
  - n* in the window (T-n): 1.26-1.73. At Mbar_Pl: n* = 2.00, M_t = 176.51 GeV, consistent (f(k_tr) = 1.89).
  - 35 consistent genuine roots (curve, item 2, census); 14 in the kill window, none failing only through f.
  - Truncation indicators in W_exp (sec. 0.3): 45 r^2 = 0.04-0.24 and Y15(theta = 45 deg) = 0.07-0.16.
  - One item-2 event (10^19.50: an inconsistent root, no consistent alternative); the census found no further root near
    the window.
- **Member 1e15 GeV:** W_exp = [10^15.75, 10^17.04] (lower edge: no-fit points below); M_t,min = 172.43 GeV at 10^16.00;
  the curve crosses 172.57 GeV between 10^16.25 and 10^16.50; T-n 1.21-1.65; M_t(Mbar_Pl) = 175.00 GeV; 36 consistent
  roots; 45 r^2 in W_exp 0.03-0.19.
- **Member 3e15 GeV:** W_exp = [10^16.00, 10^17.19]; M_t,min = 172.50 GeV at 10^16.25 (parabola 172.50); the curve
  crosses 172.57 GeV between 10^16.25 and 10^16.50; T-n 1.23-1.62; M_t(Mbar_Pl) = 174.65 GeV; 33 consistent roots;
  45 r^2 in W_exp 0.03-0.16.
- **Recorded members:** 10 m_R: W_exp [10^15.75, 10^16.91], M_t,min 172.38 GeV, T-n 1.28-1.67. Real Sigma: W_exp
  [10^15.50, 10^17.03], M_t,min 172.43 GeV (parabola 172.40), T-n 1.17-1.62.
- **C4** at the central member's C4 point (10^15.50, n* 1.379, M_t 172.29 GeV): Delta'_t(refit) = 0.373 GeV, so
  Delta'_kill = max(0.381, 0.373) = 0.381 GeV; W2 (PS gauge running at one loop) moves the refitted M_t by +0.018 GeV.
- **K13** (the two limits of the threshold wrapper, with Sigma, at Mbar_Pl and 10^16.50): every pair agrees to
  <= 2.6e-6 GeV with a split and the same consistency. (Fixed-n numbers it printed: at n = 1.50 the plain LRT+Sigma swap
  gives M_h = 146.94, M_t = 184.01 GeV at Mbar_Pl.)

### Against the map (content LRT, no Sigma)

- The fold at 10^16.10 GeV, below which the map had no fit, is gone: with Sigma the fitted curve reaches down to 10^15.25
  GeV, just above the raised unification scale.
- M_t,min falls from 172.66 GeV (map) to 172.29 GeV (central), and the curve now crosses the measured value; the map's
  curve never reached it.
- The window moves down by about a decade: 10^15.25-10^16.53 GeV (central) against the map's 10^16.12-10^17.77 GeV.
- At Mbar_Pl Sigma raises M_t from 173.53 GeV (Test M) to 176.51 GeV (central): S1's drafting estimate (+1-2 GeV after the
  refit) had the right sign at fixed k_tr. What it did not foresee is that the low-k_tr end opens up.

### Reading (sec. 5)

- **SURVIVES.** Option 1 keeps its one success in a content that realises its n: with the complex Sigma(15,2,2) that
  n != 1 needs, the multiple-point-plus-parity fit reproduces (M_h, M_t) at 2 sigma for every Sigma mass in the band
  [m_R, 3e15] GeV. The closure test did not close the route.
- **What survives is not "the Planck scale sets the numbers".** The union of the labelled members' windows is
  10^15.25-10^17.19 GeV, 1.2-3.1 decades below Mbar_Pl; at Mbar_Pl the fits give M_t = 174.65-176.51 GeV, outside even
  the kill window. The surviving reading is a multiple-point boundary a factor of about 1.5 to 150 above the unification
  scale (Lambda = 0.95e15-1.17e15 GeV across the members).
- **Question 5:** in the window M_t = 172.29-173.15 GeV, 1.4-2.3 GeV above the SM's own multiple point (170.9 GeV). By
  sec. 5 a pass this close to the SM's own near-criticality is weak evidence.
- **Caveats (sec. 5):** C-q weakens the pass (Sigma's own quartics run negative below k_tr, so the truncated potential is
  unbounded along Sigma); C-r can move it either way (the dropped Sigma-Yukawa loops are 4-24 % of Phi's at
  theta = 45 deg in the central window); C-2L is qualified by W2's +0.018 GeV.
- **What decides the rest (sec. 5): Stage b and Test BAU-L.** Test BAU-L has since passed in the doublet content under
  both X-parity declarations (its option-1 card V6-L pooled PASS as well), but its strict passes need an X_L share of
  13-51 % of the light Higgs (H1), and any sizeable share changes Test M's one-doublet matching (S1 B1). So a joint
  statement (the multiple-point fit and the baryon asymmetry in one content) is not established; Stage b (the
  singlet-fermion completion of the Majorana stand-in) is untested.
- Options 1 and 2 still exclude each other: the window needs four-dimensional Pati-Salam running up to at least 10^15.25
  GeV, while Test S's W_B sector breaks SU(4) at mu_* ~ 5e13-8e13 GeV.

### Verdict block (as printed by collect)

```
VERDICT (frozen rules): SURVIVES -- the central member has a target (TARGET (edge-limited))
  K13 (the threshold members' two limits with Sigma, round 2 finding 1): PASS
  Delta'_kill = 0.3810 GeV (max(0.381, C4's Delta'_t = 0.3730)); kill window |M_t - 172.57| <= 0.9610 GeV; target side W_exp (0.58 GeV)
  central TARGET (edge-limited)    miss -0.537 ; W_exp [(15.25, 16.532, 'unsolved/inconsistent point below', 'M_t condition')] ; kill window [(15.25, 16.841)] ; M_t,min (172.29, 15.5, parabola 172.275 at 15.387) ; n* range (1.2634, 2.0026)
  m1e15   TARGET (edge-limited)    miss -0.558 ; W_exp [(15.75, 17.036, 'unsolved/inconsistent point below', 'M_t condition')] ; kill window [(15.75, 17.382)] ; M_t,min (172.428, 16.0) ; n* range (1.2081, 1.9126)
  m3e15   TARGET (edge-limited)    miss -0.564 ; W_exp [(16.0, 17.192, 'unsolved/inconsistent point below', 'M_t condition')] ; kill window [(16.0, 17.556)] ; M_t,min (172.504, 16.25) ; n* range (1.2325, 1.888)
  m10     TARGET (edge-limited) (recorded) miss -0.576 ; W_exp [(15.75, 16.912, ...)] ; M_t,min (172.384, 15.75) ; n* range (1.2832, 1.9347)
  real    TARGET (edge-limited) (recorded) miss -0.565 ; W_exp [(15.5, 17.029, ...)] ; M_t,min (172.43, 15.75) ; n* range (1.1695, 1.8570)
  caveat C-2L: C4's W2 moves the refitted M_t at the C4 point by +0.018 GeV
  context (question 5): the SM's own multiple point, mu* fitted to M_h = 125.20, gives M_t = 170.9 GeV
```

(The per-member lines are shortened here; the full block is in SR/results/msig_collect_run1_output.txt.)

- Frozen prefix sha256 f83068f12587da355ed1cbdfaf49b7da329c28182c5b040b22a75c93e719ab0c; scripts msig_common.py
  da47631b..., msig_controls.py 5ac0d6a1..., msig_run.py 1d9c1ee8...; the pinned engine modules matched.
- Logs and records: SR/results/msig_controls_run1*, msig_curve_<member>_run1*, msig_census_<member>_<part>_run1*
  (with checkpoints), msig_c4_run1*, msig_collect_run1* (and the latest copies without the run number).

### Controls (run 1)

| control | result |
|---|---|
| K1 | pins of the prefix, the five engine modules and the three input records: PASS |
| K2-K5 | the map's reproductions without Sigma through the new code path (K2: n* 1.5583386, M_t 173.527656 GeV): PASS |
| K6, K7 | b and b_ab of LRT+Sigma; the threshold wrapper's gauge running: PASS |
| K8, K12 | null and non-null splits through full solves: PASS |
| K9 | the label, coverage, census and verdict logic on synthetic records (41 label cases): PASS |
| K10, K11, K11b | the copied fit rule against pbm_common; item 2 at 10^15.25 and with a forced inconsistent anchor: PASS |
| K13 | the threshold limits with Sigma at Mbar_Pl and 10^16.50: agree to <= 2.6e-6 GeV: PASS |
| K14 | the damped solve (R7) reproduces the undamped one: PASS |

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| central member: NO TARGET (robust) / NO TARGET (marginal) / a target / INCONCLUSIVE | 55 / 10 / 22 / 13 % | **a target** (TARGET (edge-limited)) |
| verdict: CLOSED / CLOSED (MARGINAL) / SURVIVES / SURVIVES-HEAVY-SIGMA-ONLY / INCONCLUSIVE | 40 / 14 / 22 / 12 / 12 % | **SURVIVES** |
| basis: S1's estimate (+1-2 GeV in M_t after the refit) | stated | right sign at Mbar_Pl (+3.0 GeV); the window moved down instead of closing |
| basis: Test LD's legs-off proxy (M_t 178.84 GeV at Mbar_Pl, inconsistent) | stated | the Sigma content gives 176.51 GeV at Mbar_Pl, consistent |
