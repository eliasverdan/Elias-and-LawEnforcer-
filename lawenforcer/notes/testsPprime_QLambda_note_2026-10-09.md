# Tests P' and Q-Lambda: two zero-parameter boundary tests -- frozen protocol (9 October 2026)

*Written at the author's request of 9 Oct 2026 ("run Q-Λ and P′"), from the scoping report
`notes/outside_dynamics_2026-09-30/S1_planck_criticality.txt` (sections C2 and C3).*
- *Two engine briefs of the same day (session scratch; read-only) supplied the facts. They are not part of this
  protocol.*
- *Not refereed. The author's instruction to run is taken as the approval to freeze.*
- *Frozen before any computation of the decisive quantities. Everything above the marker line at the end is frozen.
  Results are appended below it, and deviations are recorded there as deviations, with the verdict under the frozen
  rules always reported first.*

## 0. Purpose, rules and inputs

### 0.1 The two questions

Both tests replace the free scalar boundary data of the construction's Pati-Salam (PS) completions by a single boundary
condition, with zero fitted parameters.

**Test P' (asymptotic safety at the AS scale, n = 1).**
- Background:
  - P (24 Sep) put all scalar quartics to zero at k_tr = Mbar_Pl, in the composite content with n = 1. It gave
    M_h = 123.93 GeV and was INCONCLUSIVE: Delta_th = 5.54 GeV, from the neutrino-target variant.
  - Test M (25 Sep) added left-right parity (content LRT) and the multiple-point condition. It fitted n.
- P' takes Test M's model with P's asymptotic-safety boundary: lambda_h = lambda_hs = lambda_s = 0 at the transition
  scale k_tr = sqrt(g*) M_Pl, with no beta condition.
- Inputs: n = 1 (texture T0's Dirac relation), the neutrino target m_nu3 = 0.050 eV, and M_t = 172.57 GeV.
- **Prediction: M_h.**
- SM discriminator: the SM alone with lambda(k_tr) = 0 gives about 128.8 GeV, a +3.6 GeV miss. So a pass would belong to
  the construction (its heavy-singlet threshold and parity content), not to SM criticality.

**Test Q-Lambda (one boundary at the cutoff, in the leptogenesis content).**
- Content: the leptogenesis content MENU-LR, with the (10,1,3) Majorana carrier and its covariant "legs".
- At the unification point Lambda, where g4 = gL = gR, all scalar quartics vanish and beta_lambda_h = 0. This is the
  multiple-point condition placed at the cutoff.
- The Majorana coupling f(m_R) = f_3 is taken from each strict pass of Test BAU-S, with texture T0 (n = 1).
- **Predictions: M_t and M_h**, along the passes.
- SM discriminator: the SM with lambda = beta_lambda = 0 at 1.35e15 GeV gives (164.2, 112.8) GeV. So any pass belongs to
  the construction (+8 and +12 GeV).

### 0.2 Rules

1. **Freezing.** Nothing above the marker changes after freezing. The frozen record is the sha256 of the raw bytes up to
   and including the marker line, which occurs exactly once. The file is LF and is never re-saved after the freeze.
2. **Scripts and imported code.**
   - Scripts: `scripts/pq_common.py`, `pq_controls.py`, `pq_run_Pprime.py` and `pq_run_QLambda.py`.
     - Each checks the frozen-prefix hash, the pinned modules and the pinned input records at start-up.
     - Each refuses a real run until EXPECTED_SHA is set.
   - Imported unchanged:
     - `pt_engine.py` 726a5fa3...;
     - `pl_common.py` d3e794ce...;
     - `jl_common.py` 125ebbf0...;
     - `mp_common.py` 9b357228...;
     - `ld_run.py` 0c10bc35...;
     - for one secondary only, T4's `dt4_match.py` and `dt2_quartics.py`.
   - None of their start-up checks is called.
   - Run-time rebindings in force, all pre-existing and declared:
     - pl_common's `E.upper_start = pl_upper_start`;
     - inside Q-Lambda solves, `ld_run.ld_mode` (legs, carrier, damped M_t solve);
     - inside the S-delta secondary only, T4's `install()`.
   - A record-only wrapper of `pl_common.run_point` logs exceptions and re-raises them.
3. **Records.**
   - Logs: `results/pq_<name>_runN_output.txt`. Records: `results/pq_<name>_runN.json`.
   - Failed runs are kept.
   - A dry run writes only to `notes/tests_pq_2026-10-09/dry/`.
4. **Variants outside the set.** A variant that is not in a variation set may be reported, but it cannot change a
   verdict.
5. **Blindness.** Before the freeze, nothing was evaluated:
   - for P', at content LRT, LR0 or LR with n < 1.3 and M_t input < 176 GeV;
   - for Q-Lambda, at content MENU-LR with the boundary at Lambda.

   Section 0.4 lists what was evaluated.

### 0.3 Inputs

- **As P (24 Sep protocol, section 0):**
  - PDG 2024 masses and alpha_s;
  - Buttazzo et al.'s NNLO formulas (55) and (57)-(60) at mu = M_t, and their inversion;
  - M_t = 172.57 +- 0.29 GeV, M_h = 125.20 +- 0.11 GeV, alpha_s = 0.1180 +- 0.0009.
- **M_Pl = G^-1/2 = 1.2209 x 10^19 GeV** (T4's value). The asymptotic-safety scale is k_tr = sqrt(g*) M_Pl, with
  g* = 1 central and the band g* in [0.3, 1.5] (T4's).
- **P' neutrino target:** m_nu3 = 0.050 eV, varied to 0.058 eV.
- **Q-Lambda pass data:** `results/bau_sign_run_run1.json` (sha256 ec704a03...2472), the record of Test BAU-S run 1.
  - Common inputs of every pass: m_R = 4.517989547496192e13 GeV, w = 1.1815567500730402e14 GeV and
    f_max = 1.588199082971082.
  - Per pass: f_3 = M_3/w (the record's f_top) and f_2 = M_2/w.
- **Lambda_MENU** = 1.352709035781532e15 GeV (`dip_run.json`, sha256 9b6c5940...).
  - It is used only for the SM calibration (control K-Q5 and the secondary S-SM).
  - The decisive boundary sits at each solve's own Lambda.

### 0.4 Pre-freeze inventory

- **The two engine briefs of 9 Oct.** They evaluated only the following:
  - `run_point` at P's recorded central (composite content, Mbar_Pl): M_h = 123.9344 GeV, as recorded;
  - `run_point` at Test M's recorded anchor (LRT, Mbar_Pl, n = 1.5583, M_t 173.53): M_h = 125.2000 GeV, as recorded;
  - `run_point` at LD's recorded legs-off S1 point (LD content), for timing;
  - beta-function right-hand sides (the n = 1 invariance at full legs);
  - a zero-length integration;
  - the extraction of the BAU-S passes, and of their P_F status at Lambda_beta = Lambda.
- **Dry runs of the new scripts**, made before the freeze (environment PQ_DRY=1). They are restricted to:
  - P' plumbing: composite content, and the duality points of control K-P2;
  - Q-Lambda plumbing: LD's content (not MENU-LR), at recorded points and along a full stand-in curve over the pass
    values;
  - the controls of section 3.

  Their logs stay in the dry folder and are listed in the results.
- **Dry runs made before the freeze (9 Oct), and the changes they prompted.**
  - **Controls:** all of section 3 pass.
  - **P' pipeline on the stand-in** (P's composite content at Mbar_Pl-scaled k_tr, switch PQ_DEV_P).
    - It reproduces P's record: central M_h = 123.9344 GeV and P's variant shifts.
    - The machinery works, including S-delta.
    - For information only: under section 1's rules the stand-in (P's own composite case) labels PASS-WEAK.
      Excluded are W3a, W3b and W8, and Delta_th = 1.61 GeV (W6b). This repeats P's recorded post-hoc observation, and
      it is not a P' result.
  - **Q-Lambda pipeline on the stand-in** (LD's content, switch PQ_DEV_QL).
    - The curve was traced through all 134 pass values, in 1186 s, with no K-Q7 flag.
    - The stand-in sits far from the targets: M_t of about 160 GeV and M_h of about 104 GeV at its best point. That
      exposed three design faults, fixed before the freeze:
      - **The order of the labels.** A theory uncertainty above 5 GeV turned a miss by 12 GeV (M_t) and 21 GeV (M_h),
        far outside the bounds that already include it, into INCONCLUSIVE. Now Delta_th > 5 GeV blocks only a PASS
        (sections 1.5 and 2.7).
      - **A boundary below Lambda (old W1a, k_tr = Lambda/3) cannot be computed.** The engine evaluates PS couplings at
        Lambda, which then lies outside the PS segment. The boundary variation is now one-sided (W1, k_tr = 3 Lambda).
        The fixed-Lambda_MENU variant (old W12) is dropped for the same reason, since the solve's own Lambda can lie
        above it.
      - **W3b is a relabelling in Q-Lambda.** With the matching at 3 m_R, the f condition sits at the matching scale
        and the trajectory is unchanged, so its shift is zero by construction. It is kept as declared.
  - None of these runs touched a decisive point (rule 5).

## 1. Test P'

### 1.1 Model

**Test M's model** (`RESULTS_2026-09-25_mpp_parity_top_mass.md`, section 1), unchanged:
- **Content LRT:**
  - Phi(1,2,2), X_R(4,1,2) and X_L(4,2,1), complex;
  - T_R(1,1,3) and T_L(1,3,1), real;
  - three 16s.
  - One-loop gauge coefficients b = (-10, -2, -2).
- **Running:**
  - gauge at two loops;
  - Yukawas and quartics at one loop, on the reduced set: y_t, y_nu, f, lambda_h, lambda_hs, lambda_s.
  - X_L, T_R and T_L enter the gauge running only. Their quartics vanish at k_tr, and their portals are not tracked:
    Test M's declared truncation.
- **Parity:** LRT is left-right symmetric, and the gauge couplings are equal at Lambda. So gL = gR throughout (control
  K-P3).
- **Gauge fit:** (m_R, Lambda, g) from g4 = gL = gR = g at Lambda, solved together with the conditions.
- **Matching at mu_m = m_R** (tree level):
  - 1/g1^2 = (3/5)/gR^2 + (2/5)/g4^2;
  - the singlet removed with lambda = lambda_h - lambda_hs^2/lambda_s;
  - N removed through the Weinberg operator.
- **Majorana coupling:** the singlet stand-in f s N N / 2, with M_N = f w and w = 2 m_R/gR.
- **Declared zero couplings:** X_L^dag Phi X_R = 0 and tr(T Phi^dag Phi) = 0.

### 1.2 Boundary condition, unknowns and solve

- **Boundary at k_tr:** lambda_h = lambda_hs = lambda_s = 0, with no beta condition. In the Shaposhnikov-Wetterich
  reading the quartics are irrelevant at the gravitational fixed point.
- **Unknowns:** u = (ln m_R, ln(Lambda/m_R), 1/alpha_U, y_t(Lambda), y_nu(Lambda), f(Lambda)). These are equivalent to
  the Yukawas at k_tr.
- **Conditions:**
  - the gauge fit (3);
  - M_t^pole = 172.57 GeV;
  - n = y_nu^2/y_t^2 = 1 at m_R (at M_N in W4);
  - m_nu3 = 0.050 eV.
- **Prediction:** M_h, from lambda(M_t) by the inverted eq. (55).
- **Solve:** `pl_common.solve(cfg, 'P', guess)`.
  - One simultaneous 6 x 6 hybr solve. A guess is solved iff max|residual| < 1e-8.
  - cfg = `pl_common.cfg_pl(k_tr = k, n_target = 1.0)`, with Mt_in = 172.57 set explicitly.
  - Content via `jl_common.swap_content(mp_common.CONTENTS[content])`.
- **Guesses, in the declared order:**
  - G1: the gauge part of Test M's anchor snap (`results/pbm_curve_LRT.json`, 'anchor'), u[:3] =
    (31.42222405840378, 3.0929214230050412, 43.88187584822378), with P's central Yukawas
    (0.4246601227306459, 0.42663096604331774, 0.6292214946283816);
  - G2-G5: the same gauge part with P's four Yukawa triples (0.43, 0.43, 0.62), (0.42, 0.42, 0.50),
    (0.44, 0.45, 0.75) and (0.45, 0.46, 1.00);
  - G6: the gauge part of `mp_common.content_guess('LRT')`, with P's central Yukawas.

  A variant first tries the central solution's u, then G1-G6. For W10 and W11 the gauge part of G6 comes from their
  own content.
- **Roots.**
  - Every guess is tried.
  - The distinct solved roots (|du| > 1e-6) are recorded.
  - The selected root is the first consistent one (section 1.3) in the declared order. If none is consistent, it is the
    first solved one.
  - At the central: if another consistent root differs in M_h by more than 0.5 GeV, the verdict is INCONCLUSIVE.

### 1.3 Consistency

**Conditions:**
- (a) Solved, and f in (0, sqrt(4 pi)) at k_tr and where f is defined.
- (b) Every coupling perturbative on [M_t, k_tr].
- (d) lambda_s > 0 where s is removed.
- (e) Continuity, at the central only. Re-solving from the central u at the neutrino target x (1 +- 10^-3) changes M_h
  by at most 0.1 GeV each way, and keeps the sign of lambda_s at removal. This guards against the near-singular
  threshold lambda_hs^2/lambda_s.

**Required:**
- (a), (b) and (d) for the central and for every variant;
- (e) for the central.

(a), (b) and (d) are `mp_common.consistency`, unchanged.

**Recorded, not required:**
- Test M's (c), lambda_h >= 0 on [mu_m, k_tr). It is the multiple-point principle's degenerate-vacuum condition. With
  M_t fixed and the quartics starting at zero, lambda_h dips below zero just under k_tr: P's record has betacond -0.313
  and min lambda_h -0.0016.
- PS boundedness, and the SM zero crossings (electroweak metastability).

### 1.4 Variation set (defines Delta_th)

Each variant re-solves the six conditions.

| label | variation |
|---|---|
| W1a, W1b | k_tr = sqrt(0.3) M_Pl and sqrt(1.5) M_Pl (the g* band) |
| W2 | PS gauge running at one loop |
| W3a, W3b | matching scale m_R/3 and 3 m_R |
| W4 | s and N removed at their computed masses |
| W5 | SM running at three loops |
| W6a, W6b | alpha_s = 0.1171 and 0.1189 |
| W7a, W7b | Buttazzo theory terms (dlam, dyt) = +-(0.00030, 0.00050) |
| W8 | m_nu3 = 0.058 eV |
| W9a, W9b | lambda_i(k_tr) = +0.003 and -0.003 for all three quartics (a proxy for the finite fixed-point value) |
| W10 | content LR0 (X_L only, no triplets) |
| W11 | content LR (LRT plus a real (15,1,1)) |
| W13a, W13b | M_t input 172.57 + 0.29 and 172.57 - 0.29 GeV |

- **Exclusion:** a variant is excluded if no guess solves it, or if its selected root fails (a), (b) or (d).
- **Delta_th(M_h)** = max over the non-excluded variants of |M_h,variant - M_h,central|.
- **Cap:** if more than 4 of the 18 variants are excluded, the verdict is INCONCLUSIVE.

### 1.5 Decision rule P'-H

- **FAIL** if no guess solves the central, or the central fails (a) or (b): there is no consistent asymptotic-safety
  completion with these inputs.
- **INCONCLUSIVE** if any of these holds:
  - the central fails (d) or (e);
  - the root ambiguity of section 1.2;
  - the cap is exceeded.
- **Otherwise,** with bound = 2 x 0.11 + Delta_th(M_h):
  - FAIL if |M_h - 125.20| > bound;
  - PASS if |M_h - 125.20| <= bound and Delta_th(M_h) <= 5 GeV;
  - INCONCLUSIVE if |M_h - 125.20| <= bound but Delta_th(M_h) > 5 GeV, since such a bound is not predictive.
- **Sublabels:**
  - SHARP if Delta_th <= 1 GeV, WEAK otherwise.
  - A PASS is marked "threshold-sensitive" if the S-delta-shifted M_h (section 1.6) fails the same bound.

### 1.6 Secondary reports (not decisive)

- **S-SM:** the SM with lambda(k_tr) = 0 and M_t = 172.57, at the three k_tr. Delta_PS' = M_h(P') - M_h^SM.
- **S-sib:** P's composite content at k_tr = M_Pl. It isolates content and parity.
- **S-bridge:** LRT at k_tr = Mbar_Pl. It isolates k_tr against P.
- **S-n:** n = 0.5, 1.5 and 2.0.
- **S-pole:** at the central, lambda_s(mu_m), lambda_hs^2/lambda_s / |lambda(mu_m)|, M_s/m_R, and the (e) probe values.
- **S-delta:**
  - What: T4's one-loop threshold correction delta at the central (`dt4_match.delta_at`, model M1), iterated in P-mode
    to |d delta| < 1e-6, and the shifted M_h.
  - Where: the last step of the run, after `install()`.
  - A failure is recorded as not evaluated.
- **S-stab:** (c), PS boundedness, the SM zero crossings, and betacond at k_tr.

## 2. Test Q-Lambda

### 2.1 Model

**Content MENU-LR** (`dip_common.py` line 648):
- Phi(1,2,2), Sigma(15,2,2), S_L and S_R (6,1,1), Delta_R(10,1,3) and Delta_L(10,3,1), one complex copy each;
- three 16s;
- b = (4/3, 26/3, 26/3).

It is installed by `ld_run.ld_mode('P', eps = 1, scalars = MENU_LR)`:
- **The (10,1,3) carrier data** (cW = 1/sqrt2, and the (10,1,3) gauge boxes and Casimirs).
- **LD's covariant legs, P variant:**
  - the increments 16 pi^2 (dy_t, dy_nu, df) = (7.5 y_t, 7.0 y_nu, 4.5 f) F, with F = f^2;
  - Delta_L couples with f_L = f.
- **The damped M_t solve.**

**Reduced fields:** h (h_u of Phi) and s (the nu^c nu^c radial mode of Delta_R). Sigma, S_L, S_R, Delta_L and the other
components of Delta_R enter the gauge running only. Their quartics vanish at k_tr and their portals are not tracked:
the declared truncation.

**One Majorana coupling, f = f_3.** f_1 and f_2 are dropped. W8 bounds this.

**Texture T0:** n = 1 at m_R. At full legs the y_t and y_nu beta functions coincide at y_t = y_nu, so n = 1 holds on
the whole PS segment (control K-Q2).

**Matching, Weinberg operator and outputs:** as LD. With the neutrino-mass condition replaced (2.2), the Weinberg
correction enters only the recorded m_nu.

### 2.2 Boundary at the cutoff, unknowns and conditions

- **Boundary:** k_tr = Lambda, the solve's own unification point.
  - The point function sets k_tr = exp(u_0 + u_1) before each run, so the upward run has zero length.
  - At k_tr: lambda_h = lambda_hs = lambda_s = 0 and beta_lambda_h = 0.
  - With g4 = gL = gR = g and n = 1 there, the condition reads 8 y_t^4 = 3 g^4 (control K-Q7).
- **Unknowns:** u (6, as in 1.2), plus the M_t input by self-consistency.
- **Conditions:**
  - the gauge fit (3);
  - betacond = 0;
  - n = 1 at m_R (at M_N in W4);
  - f(m_R) = f_3 (in W4, the f used at M_N).

  The last is implemented by the point function, which reports f in the neutrino-mass slot, so residual[5] =
  ln(f/f_3). Control K-Q3 checks this.
- **Outputs:** M_t and M_h.
- **Solve:** `pl_common.solve_Q` with the point function. Inside ld_mode it is `ld_run.ld_solve_Q`: tol 1e-8, M_t
  self-consistency to 1e-6 GeV, and the damped fallback.

### 2.3 The pass set

- **Source:** every strict pass of BAU-S run 1, with BAU-S's strict rule: accepted, R_lo >= 0.980392,
  R_core_lo >= 0.490196, not DL2, hierarchical, Delta <= 10.
  - That is 165 passes: S plus profile bins (H1 30, H2 106), S-sign 15, and V3-S 14.
- **Exclusion:** one pass is not P_F-consistent once Lambda_beta is pinned at Lambda (V3-S|H2 index 100, f_3 = 0.4339).
  It is excluded.
- **The set:** 164 passes. Their f_3 range is [0.75259, 1.58820], with about 134 distinct values to 1e-6.
- **Every other engine input is common to all passes.** So the decisive object is one curve in f_3, evaluated at the
  distinct pass values.

### 2.4 Tracing the curve

- **Start: f_ref = 1.2.** Initial guess:
  - the gauge part of `E.gauge_fit(1.5, E.default_cfg())` inside ld_mode('P', eps = 0, MENU-LR);
  - y_t(Lambda) = y_nu(Lambda) = (3/8)^(1/4) g;
  - f(Lambda) tried in the order 1.4, 1.2, 1.6, 2.0;
  - M_t input 172.57.
- **Continuation:** natural continuation in f_3 from f_ref, upward and then downward, through the sorted distinct pass
  values. Each solve starts from the previous solution.
  - **On a failure:** intermediate values are inserted, halving the gap up to 6 times.
  - **End of a branch:** if that also fails, the branch ends there. The end is classified as:

    | end | condition |
    |---|---|
    | POLE | at the last solved point, \|lambda_s(removal)\| < 1e-3 and decreasing over its last three points |
    | NONPERT | f(Lambda) >= sqrt(4 pi) at the last solved point |
    | NUMERICAL | otherwise |

  - **Beyond an end:** every remaining pass value is attempted once by a direct solve from the analytic guess of the
    start, with f(Lambda) scaled from the last solved point. Unsolved values are recorded as UNSOLVED.

### 2.5 Consistency (per pass point)

- **Required:**
  - (a) solved, and f in (0, sqrt(4 pi)) at k_tr and where defined;
  - (b) perturbative on [M_t, k_tr];
  - (d) lambda_s > 0 at removal.

  These are `mp_common.consistency`, unchanged. (a) is strict: there is no tolerance at the 60 passes near the cap.
- **Recorded, not required:**
  - (c), lambda_h >= 0 below k_tr;
  - the sign of lambda(M_t). The linear inversion gives a negative M_h when lambda(M_t) < 0, and such a point simply
    fails the M_h bound.

### 2.6 Variation set (defines Delta_th)

- **Where:** the variants are evaluated at f_best. f_best is the consistent pass point that minimises
  chi^2 = ((M_t - 172.57)/0.29)^2 + ((M_h - 125.20)/0.11)^2. If no pass point is consistent, f_best is the solved pass
  point that minimises |M_t - 172.57|.

| label | variation |
|---|---|
| W1 | k_tr = 3 Lambda (one-sided: a boundary below Lambda cannot be computed, section 0.4) |
| W2 | PS gauge at one loop |
| W3a, W3b | matching scale m_R/3 and 3 m_R (W3b is a relabelling with zero shift, section 0.4) |
| W4 | s and N removed at their computed masses |
| W5 | SM at three loops |
| W6a, W6b | alpha_s +- 1 sigma |
| W7a, W7b | Buttazzo theory terms +- (0.00030, 0.00050) |
| W8 | f imposed as (f_3^4 + f_2^4)^(1/4), the truncation bound, using the largest f_2 among the passes at f_best |

- Each variant starts from the f_best solution.
- **Exclusion:** as 1.4.
- **Delta_th(M_t) and Delta_th(M_h):** the maxima over the non-excluded variants.
- **Cap:** more than 3 of the 11 excluded makes the verdict INCONCLUSIVE.

### 2.7 Decision rule

**Bounds at each solved pass point:**
- T-ok: |M_t - 172.57| <= 2 x 0.29 + Delta_th(M_t);
- H-ok: |M_h - 125.20| <= 2 x 0.11 + Delta_th(M_h);
- with Delta_th taken at f_best.

**Labels, in this order:**
1. **PASS** if some consistent pass point has T-ok and H-ok, the cap holds, and both Delta_th <= 5 GeV.
   - SHARP if both Delta_th <= 1 GeV, WEAK otherwise.
2. **INCONCLUSIVE** if any of these holds:
   - the cap is exceeded;
   - fewer than 80 % of the distinct pass values are solved;
   - some consistent pass point has T-ok and H-ok, but a Delta_th exceeds 5 GeV.

   Delta_th > 5 GeV blocks only a PASS. A miss outside bounds that already include it stays a miss.
3. **INCONSISTENT** if some pass point has T-ok, and every pass point with T-ok fails (d) (lambda_s <= 0).
4. **FAIL** otherwise.

### 2.8 Secondary reports (not decisive)

- **S-SM:** the SM with lambda = beta_lambda = 0 at mu* = Lambda(f_best), two loops; and at Lambda_MENU.
- **S-legs-off:** the curve at eps = 0 (the content shift alone) at f_3 = 0.8, 1.2 and 1.5.
- **S-curve:** per pass point:
  - M_t, M_h and lambda(M_t);
  - lambda_s and lambda_hs at removal;
  - PS min lambda_h;
  - f(Lambda) and f(m_R);
  - y_t(m_R) and y_t(Lambda)/g;
  - m_R, Lambda, g, M_N and the engine's m_nu;
  - (a)-(d).
- **S-intervals:** the f_3 intervals where T-ok holds, where H-ok holds, and where lambda_s > 0.

## 3. Controls (`pq_controls.py`; they must pass before either run counts)

**K-0 Hashes.** The prefix, the pinned modules and the pinned input records.

**P' controls:**

| control | criterion |
|---|---|
| K-P1 | P's central (composite, Mbar_Pl, M_t 172.57, n 1, m_nu 0.050), re-solved by the new solve path from P's recorded u and from G2: M_h = 123.9344 +- 0.01 GeV. P's W8, re-solved from its recorded u, fails (d). |
| K-P2 | P-Q duality in LRT at recorded multiple-point solutions: the P-mode solve with M_t input = the recorded M_t and n_target = the recorded n returns the recorded M_h within 1e-3 GeV, with \|betacond\| < 1e-6 |
| K-P3 | parity: b(LRT) = (-10, -2, -2), and \|gL - gR\| < 1e-12 at mu_m and k_tr on the K-P2 (ii) solution |
| K-P4 | the SM reference: lambda(1.22e19) = 0 gives M_h = 128.7705 +- 0.01 GeV |
| K-P5 | root census at K-P1: every solved guess gives the same root |

The K-P2 points:
- (i) Test M's anchor: Mbar_Pl, n = 1.5583386228115232, M_t = 173.52765643505185, M_h = 125.20000;
- (ii) T4.C: k_tr = 1.2209e19, n = 1.6207967263843432, M_t = 174.01939909783704, M_h = 125.20002;
- (iii) Test M's S1: n = 1 at Mbar_Pl, M_t = 180.71165037614406, M_h = 143.08496;
- (iv) the map's plane: n = 1 at 10^19.00, M_t and M_h from `pbm_plane_12_19.json`.

**Q-Lambda controls:**

| control | criterion |
|---|---|
| K-Q1 | inside ld_mode('P', MENU-LR): b = (4/3, 26/3, 26/3); bab left-right symmetric; the carrier equals CONTENTS['general']; the content list equals `dip_common.py`'s MENU_LR line; `restored_ok()` after exit |
| K-Q2 | the legs: increments (7.5, 7.0, 4.5) against the original ps_rhs; at eps = 1 and y_t = y_nu, d ln y_t = d ln y_nu to 1e-12; at eps = 0, identical to ps_rhs |
| K-Q3 | the plumbing at LD's recorded legs-off S1 point (LD content, eps = 0, k_tr = Mbar_Pl): run_point reproduces M_t = 178.8429 +- 1e-3 GeV. In f mode at the same u, with k_tr fixed and f_3 := its f(m_R), residual[5] = ln(f_def/f_3) = 0 to 1e-12, and residual[0:5] equal the m_nu-mode residuals |
| K-Q4 | the zero-length upward run: with k_tr = Lambda, the state at k_tr equals the state at Lambda, with zero quartics |
| K-Q5 | the SM calibration: lambda = beta_lambda = 0 at 1.3527e15 GeV (two loops) gives (164.21, 112.75) +- 0.02 GeV |
| K-Q6 | the pass extraction: the counts 30/106/15/14/0; f_top = M_3/w to 1e-12; 164 passes after the P_F exclusion |
| K-Q7 | per solved point, checked in the run: \|6 y_t^4 + 2 y_nu^4 - 3 g^4\|/(3 g^4) < 1e-8 at k_tr; \|gL - gR\| < 1e-12; \|n(Lambda) - 1\| < 1e-8; \|f/f_3 - 1\| < 1e-8; k_tr = Lambda to 1e-12. A failure flags the point |

## 4. Stated priors (before running)

**P':**
- PASS 15 % (SHARP 5 %), FAIL 30 %, INCONCLUSIVE 55 %, from the scoping.
- The near-singular heavy-singlet threshold that made P inconclusive is present here too.

**Q-Lambda:**
- PASS 5 %.
- Drafting estimate (scoping):
  - lambda_s > 0 needs f_3 >~ 1.05;
  - the legs keep M_t near 172.6 only at f_3 ~ 0.7;
  - so the most likely labels are INCONSISTENT or FAIL.
- One-loop hand estimate (brief): (c) would need f(Lambda) <~ 0.97, which is why (c) is recorded, not required.

## 5. What the tests can and cannot conclude

**P' PASS.**
- One prediction (M_h) from asymptotic safety plus the construction's content, parity, n = 1 and the neutrino target,
  with zero fitted parameters.
- The construction's share is Delta_PS'.
- It does not settle the content split (the doublet carrier against the triplets) or the vacuum, which stays declared.

**Q-Lambda PASS.**
- Two predictions (M_t and M_h) from one boundary at the cutoff, in the content where leptogenesis passed. That would
  be the first joint dynamics-plus-cosmology closure.
- INCONSISTENT or FAIL closes that joint route.

**INCONCLUSIVE.** The boundary data do not determine the answer with these inputs (P' as P).

**Neither test** derives the vacuum, the family number or flavour.

## 6. Implementation

**`pq_common.py`** (a library; no output at import):
- The hash, pin, dry-run and record machinery (pattern of `msig_common.py`).
- P' helpers: the solve with roots, the consistency incl. (e), the variants, the decision, the secondaries.
- Q-Lambda helpers: the point function, the pass extraction, the curve tracer, the per-point checks, the decision, the
  secondaries.

**`pq_controls.py`.** Section 3. It writes `pq_controls_runN.json`.

**`pq_run_Pprime.py` and `pq_run_QLambda.py`.** Each:
- re-runs the controls it depends on, under the same prefix, and aborts if any fails;
- runs its test;
- writes its log and record.

(Results follow below; nothing above this line was edited after the run.)


## Freeze record (appended 9 October 2026, at freezing)

- **Prefix sha256** (up to and including the marker line):
  `cdcaa6a4db8f748f6c56134bc7e33bdea64c99d307404ed7bd47a794977cdf04`.
- **Approval.** Frozen on the author's instruction to run the two tests. Not refereed.
- **Start-up check.** `scripts/pq_common.py` (EXPECTED_SHA) checks the prefix at start-up for every script.
- **Dry-run records (pre-freeze; listed in section 0.4)** are in `notes/tests_pq_2026-10-09/dry/`:
  - `pq_controls_run1`, `pq_Pprime_run1` (switch PQ_DEV_P) and `pq_QLambda_run1` (switch PQ_DEV_QL);
  - each as a log and a JSON record.
- **Interpreter:** the Codex 3.12 runtime (`<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe`), with numpy and
  scipy from `scripts/_deps`.


## Results: controls (run 1, 9 October 2026)

- **Script:** `scripts/pq_controls.py`.
- **Log and record:** `results/pq_controls_run1_output.txt` and `results/pq_controls_run1.json`.
- **K-0:** the prefix check passes (cdcaa6a4...), and so do every module pin and input-record pin.
- **Every control passes:**
  - K-P1: 123.934429 GeV from P's u and from G2; P's W8 fails (d).
  - K-P2: the four duality points within 1e-6 GeV.
  - K-P3: b(LRT) = (-10, -2, -2), with |gL - gR| = 0.
  - K-P4: 128.770544 GeV.
  - K-P5: one root from 7 guesses.
  - K-Q1-K-Q4: exact.
  - K-Q5: (164.2132, 112.7462).
  - K-Q6: counts 30/106/15/14/0; 164 kept; 134 distinct f_3 in [0.75259, 1.58820].
- **Re-runs:** both run scripts re-ran their controls under the same prefix, with the same results.

## Results: Test P' (run 1, 9 October 2026)

- **Scripts:** `scripts/pq_run_Pprime.py` (sha256 b97147d4...), with `pq_common.py` (d32b81f0...).
- **Log and record:** `results/pq_Pprime_run1_output.txt` and `results/pq_Pprime_run1.json`. 223 s.

### Verdict under the frozen rules: INCONCLUSIVE

- **The central fails (d):** lambda_s at removal is -0.0139. The declared Pati-Salam-breaking vacuum is radially
  unstable.
- **The cap is exceeded:** every one of the 18 variants is excluded.
  - 17 have lambda_s < 0 at removal, from -0.0094 (W9a) to -0.0427 (W3a).
  - W3b has no solution, as in P.
- So Delta_th is undefined, and no P'-H bound applies.

### Central solution (recorded; not a valid vacuum)

| quantity | value |
|---|---|
| m_R, Lambda, g | 4.518e13 GeV, 9.919e14 GeV, 0.53505 |
| y_t, y_nu, f at k_tr = M_Pl | 0.3531, 0.3567, 0.4478 |
| y_t = y_nu, f at m_R | 0.4585, 0.5615 |
| M_N | 9.38e13 GeV |
| lambda_h, lambda_hs, lambda_s at m_R | -0.00205, +0.00724, -0.01391 |
| lambda(m_R) = lambda_h - lambda_hs^2/lambda_s | +0.00171 (the Schur term has the wrong sign) |
| M_h | 128.26 GeV |

- **(e) continuity holds:** the probes move M_h by +-0.018 GeV, with lambda_s negative throughout. The central is
  therefore not at the pole: lambda_s is robustly negative.
- **Recorded:**
  - (c) fails: min lambda_h = -0.0031, betacond -0.421;
  - the PS potential is unbounded;
  - the SM quartic has no zero crossing.
- **Variant M_h values** (all invalid, since lambda_s < 0) lie in 126.2-132.0 GeV.
  - The largest moves are W9a (+3.72), W9b (-2.06), W6a (+1.54) and W6b (-1.22).

### Secondary reports (not decisive)

- **S-SM:** the SM with lambda(k_tr) = 0 gives 128.78, 128.77 and 128.77 GeV at the three k_tr. So Delta_PS' = -0.51 GeV,
  formally, since the central is invalid. P's composite content gave -4.85 at Mbar_Pl.
- **S-sib, P's composite content at k_tr = M_Pl:** consistent, M_h = 123.41 GeV, with lambda_s = +0.0173 and
  f(m_R) = 0.667.
- **S-bridge, LRT at Mbar_Pl:** lambda_s = -0.0117, so invalid. M_h = 128.62 GeV.
- **S-n:**

  | n | lambda_s | M_h (GeV) | f(m_R) | valid |
  |---|---|---|---|---|
  | 0.5 | -0.041 | 126.36 | | no |
  | 1.5 | +0.122 | 122.64 | 0.84 | yes |
  | 2.0 | +0.553 | 118.87 | | yes |

- **S-pole:** lambda_s(mu_m) = -0.0139, lambda_hs = +0.0072, and the Schur ratio is -2.20.
- **S-delta:** delta = -2.15e-3, giving M_h = 127.66 GeV. T4's heavy-scalar positivity fails, because the radial mode
  is tachyonic.

### Reading

**At n = 1, the asymptotic-safety boundary in Test M's model leaves no stable declared vacuum anywhere in the variation
set.**
- **The mechanism.** The heavy singlet's quartic starts at zero at k_tr.
  - The gauge boxes drive it negative.
  - The Majorana loop is the only positive source, with f fixed by the neutrino target. Here it is too weak.
- **What tips it, compared with P's composite content.** The left-right content raises m_R (4.52e13 against 3.82e13 GeV)
  and so w. The neutrino target then needs a smaller f (0.56 against 0.67), and the Majorana loop loses. W10 (X_L only)
  and W11 behave the same way.

**So the label is INCONCLUSIVE, but the content is structural.** Asymptotic safety's zero quartics, together with this
content, n = 1 and m_nu3 = 0.050 eV, give radially unstable Pati-Salam breaking.

**The vacuum is stabilised only by raising n.** That needs the (15,2,2) admixture, an extra input.
- At n = 1.5 the Higgs mass is 122.6 GeV, and at n = 2 it is 118.9 GeV, both below 125.2.
- Reaching 125.2 needs n between 1 and 1.5, at the lambda_s = 0 pole, where M_h hangs on a singular threshold. That would
  be a fit, not a prediction.

**Against the stated priors** (PASS 15, FAIL 30, INCONCLUSIVE 55 %), the outcome is the most likely one. But the reason
is stronger than P's: not a large Delta_th, but no stable vacuum at all.


## Results: Test Q-Lambda (run 1, 9 October 2026)

- **Scripts:** `scripts/pq_run_QLambda.py` (sha256 7b8d803c...), with `pq_common.py` (d32b81f0...).
- **Log and record:** `results/pq_QLambda_run1_output.txt` and `results/pq_QLambda_run1.json`. 1287 s.
- **The curve:**
  - started at f_ref = 1.2 from the first f(Lambda) guess (1.4);
  - both branches ran to their ends, with no branch end;
  - all 134 distinct pass values solved (100 %), with no K-Q7 flag.

### Verdict under the frozen rules: INCONSISTENT

- **Delta_th at f_best = 1.050328:**
  - Delta_th(M_t) = 1.91 GeV (W1);
  - Delta_th(M_h) = 9.14 GeV (W3a; f_best sits just above the lambda_s = 0 pole);
  - W4 is excluded (lambda_s < 0 at M_s): 1 of 11, so the cap holds.
- **Bounds:** M_t within 2.49 GeV; M_h within 9.36 GeV.
- **T-ok holds at exactly two pass points:**
  - f_3 = 0.752595 (S-sign|H2) and 0.758400 (S-profile bin 8|H2);
  - both fail (d), with lambda_s = -0.111 and -0.109.
- **No consistent pass point is T-ok.** Hence INCONSISTENT, the label the scoping expected (PASS prior 5 %).

### The curve (S-curve; selected pass points)

| f_3 | M_t (GeV) | M_h (GeV) | lambda_s | lambda_hs | f(Lambda) | Lambda (GeV) | consistent |
|---|---|---|---|---|---|---|---|
| 0.752595 | 171.32 | 125.70 | -0.1106 | +0.0042 | 0.755 | 1.38e15 | no (d) |
| 0.758400 | 171.19 | 125.45 | -0.1092 | +0.0044 | 0.762 | 1.38e15 | no (d) |
| 0.877438 | 168.10 | 119.87 | -0.0713 | +0.0084 | 0.918 | 1.45e15 | no (d) |
| 0.962207 | 165.44 | 116.20 | -0.0303 | +0.0115 | 1.043 | 1.51e15 | no (d) |
| 1.012984 | 163.55 | 52.75 | +0.0018 | +0.0135 | 1.125 | 1.56e15 | yes (next to the pole) |
| 1.050328 | 162.16 | 106.13 | +0.0299 | +0.0150 | 1.189 | 1.59e15 | yes (f_best) |
| 1.588199 | 121.01 | 58.92 | +1.4234 | +0.0350 | 3.061 | 2.90e15 | yes (cap) |

- **Consistent region:** f_3 in [1.013, 1.588], 124 of the 134 values.
  - There M_t lies in 121.0-163.5 GeV and M_h in 52.8-106.1 GeV.
- **The lambda_s = 0 pole** lies between f_3 = 0.962 and 1.013.
- **(c)** (lambda_h >= 0 below k_tr, recorded) holds only at the 7 lowest values, all on the lambda_s < 0 side.

### Secondary reports (not decisive)

- **S-SM:** the SM with lambda = beta = 0 gives (164.41, 113.09) GeV at Lambda(f_best) = 1.59e15, and (164.21, 112.75) at
  Lambda_MENU.
- **S-legs-off** (eps = 0, the content shift alone): f_3 = 0.8, 1.2 and 1.5 give M_t = 178.85, 178.64 and 178.40 GeV and
  M_h = 141.1, 138.9 and 139.0 GeV. lambda_s < 0 at 0.8.
  - The covariant legs are what pull M_t down by 7-57 GeV across the range.
- **S-intervals:**
  - T-ok on [0.7526, 0.7584];
  - H-ok on [0.7526, 0.9622];
  - lambda_s > 0, and consistency, on [1.0130, 1.5882].
  - The T-ok and H-ok intervals and the consistent interval are disjoint.

### Reading

**A near miss of the "close but off" kind.**
- At the two lowest leptogenesis passes (f_3 = 0.75), the boundary at the cutoff gives M_t = 171.3 GeV and
  M_h = 125.7 GeV, with zero fitted parameters. That is 1.25 GeV and 0.5 GeV from the measured values.
- There lambda_hs is small (0.004). So the light quartic is not an artefact of the singular threshold: lambda(m_R) is
  about lambda_h, about +0.001.
- But the heavy (10,1,3) radial quartic lambda_s is negative (-0.11). The declared Pati-Salam-breaking vacuum is
  therefore unstable along the nu_R line.

**Where the vacuum is stable (f_3 >= 1.013), the light masses miss badly** (M_t <= 163.5 GeV).

**Why there is a squeeze.**
- One coupling, f, does two jobs here:
  - Its legs drag y_t down. M_t is right only at f_3 = 0.75.
  - Its Majorana loop is the only positive source for lambda_s against the (10,1,3) gauge boxes. lambda_s > 0 needs
    f_3 >= 1.01.
- The scoping's drafting estimate predicted this almost exactly: lambda_s > 0 at f_3 >~ 1.05 and M_t near 172.6 at
  f_3 ~ 0.7, missing by a factor of about 1.5 in f. It is Trap 3 ("one object, two jobs") in a new place.

**So the joint dynamics-plus-cosmology closure in the triplet content is closed.**
- A rescue would need an extra positive contribution to lambda_s that leaves y_t alone. For example, a (10,1,3)
  self-quartic invariant or a portal that does not start at zero at the cutoff.
- That is a new boundary datum: exactly the free input the test was meant to remove.

## Combined conclusion (9 October 2026)

| test | stated prior | outcome |
|---|---|---|
| controls | -- | ALL PASS |
| P' (asymptotic safety, M_Pl, n = 1) | PASS 15 %, INCONCLUSIVE 55 % | INCONCLUSIVE: no stable declared vacuum at the central or at any of the 18 variants (lambda_s < 0) |
| Q-Lambda (one boundary at the cutoff, BAU content) | PASS 5 % | INCONSISTENT: M_t and M_h right only at f_3 = 0.75, where lambda_s = -0.11 |

**Both zero-parameter boundary tests fail at the same place: the heavy singlet's quartic lambda_s.**
- With the quartics starting at zero at the boundary, the (10,1,3) or (4,1,2) gauge boxes drive lambda_s negative.
- The only positive source is the Majorana loop, and its strength is fixed elsewhere: by the neutrino target in P', and
  by the leptogenesis passes in Q-Lambda.
- Where that strength is right for the light sector, it is too weak for the heavy one.

**Neither test yields a prediction.** The light-sector near miss of Q-Lambda (171.3 and 125.7 GeV) is recorded as a
signal, not a result. A follow-up would need a declared extra stabilising datum, i.e. a new input, and it would have to
be pre-registered with a new observable.
