# Test LD-P: deciding Test LD's variant P by joint continuation — frozen protocol (28 September 2026)

*An addendum to `RESULTS_2026-09-27_testLD_covariant_majorana.md` (Test LD). Written at the author's request ("decide
variant P with a joint continuation"). Frozen before any computation of its decisive quantity. Everything above the
marker line at the end is frozen. Results are appended below it; deviations are recorded there, and the verdict under
the frozen rules is reported first.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **Where Test LD left variant P.** Test LD's runs 3–4 (declared numerical deviations) reached the fully covariant
  model at n = 1.558. Their fixed-n scan then solved only n ∈ [1.35, 3.0], so the label is INCONCLUSIVE (a solver
  failure). On that range:
  - every point has λ(M_t) between −6.0 and −7.7 (the engine's M_h ≈ −2800 to −3700 GeV; M_h is linear in
    λ(M_t));
  - M_t = 128–148 GeV;
  - no f pole.
- **Variant R** is decided (FAIL: a complete scan, M_h ≤ 113.4 GeV on the physical branch).
- **Q.** Does variant P have a genuine fit, M_h = 125.20 GeV at some n ∈ [0.25, 4.0], on a solution connected to the
  legs-off fits within λ_s > 0? If so, is that fit consistent, and does its M_t pass?
  - "Connected" means connected by continuation within the λ_s > 0 sheet (λ_s at the removal scale). The two sides of
    the Schur-complement pole λ_s = 0 are disconnected sheets. On the λ_s < 0 side the declared ν_R vacuum does not
    exist (consistency (d)).
- **Known before freezing** (the derivation stage and the pre-freeze review,
  `notes/ld_fvs_derivations_2026-09-27/LDP_referee_prefreeze.txt`). Nothing was run for P with ε > 0.
  - The legs-off fit S1 (ε = 0): n* = 1.4906, M_t = 178.84 GeV, non-perturbative (f(k_tr) = 8.8).
  - A second legs-off fit S1′ on the λ_s > 0 sheet (ε = 0): n* = 0.456, M_t = 198.5 GeV, λ_s = +0.0045, consistent
    at ε = 0. It fails Test LD's ±10⁻⁴ continuity validation (0.125 GeV > 0.1).
  - The ε = 0 branch in n:
    - An unguarded corrector jumps across the Schur pole near n = 0.54.
    - With the sheet guard the S1 sheet continues to n = 0.303, where λ_s → 0⁺ (draft: 74 of 76 grid starts; n = 0.25
      and 0.30 lie beyond the pole).
    - Run 3's S1 scan made the jump, so run 3's S1 record missed S1′.
  - Variant R's fitted curve from S1 (the information record S4 below): it folds at ε_max = 0.863 and returns to
    ε = 0 at S1′, so it has no ε = 1 fit, in line with run 3's R FAIL.
  - The controls C-P1, C-P2 and C-P4 pass on the draft.
  - The decisive quantity, P at ε > 0, is unknown.

### 0.2 Rules

1. **Freezing.** The sha256 of the prefix up to and including the marker is checked by the script at start-up. The
   hash must be set in the script; a draft run fails C-P0.
2. **Files.** Script `scripts/ldp_run.py`; logs `results/ldp_run_runN_output.txt`; record `results/ldp_run.json`,
   with a per-run copy `results/ldp_run_runN.json` (environment variable LDP_RUN).
3. **Imported code.**
   - `scripts/ld_run.py` at its run-4 state, sha256
     `1a2813444a137cd4f5130f3cd85a2d5a66979a31dad9a700c0c7936df82026ed`: `ld_mode`, the variant-P ps_rhs wrapper,
     the (10,1,3) carrier entry and the P Weinberg correction.
   - Through it, the engine files pinned by Test LD, unchanged. Their hashes are checked again.
4. **One disclosed change to the model's parametrisation, not to the model.**
   - The continuation parameter ε multiplies the ps_rhs increments (as in Test LD) and also the exponent of the P
     Weinberg correction: exp(−ε I_extra). In Test LD's runs it was applied at full strength for every ε.
   - At ε = 1 the model is exactly Test LD's variant P (checked by C-P6). At ε = 0 it is the legs-off LD model (Test
     LD's S1) for both variants.
5. **Runtime.** Codex CPython 3.12. Method B runs its grid points in 10 parallel worker processes (multiprocessing,
   spawn), each importing the same code.

### 0.3 The system solved

- **Unknowns.** z = (u, M_t,in), where u = (ln m_R, ln(Λ/m_R), α_U⁻¹, y_t(Λ), y_ν(Λ), f(Λ)) are Test M's Q unknowns.
- **Equations.** G(z; n, ε) = 0, with seven components:
  - the six residuals of `pl_common.residual(u, cfg, 'Q')`: the three gauge fits, β_λh(k_tr) = 0, n(m_R) = n and
    log(m_ν3/0.050 eV);
  - (M_t,pred(u) − M_t,in)/1 GeV.
- The seventh component states the M_t self-consistency as an equation instead of Test M's fixed-point iteration. The
  solution set is the same.
- **Settings.** Test LD's central settings: k_tr = M̄_Pl, two-loop PS gauge running, matching at m_R, and v3 = v7 =
  False.

### 0.4 The continuation method (pseudo-arclength with a sheet guard)

- **The unknown vector** is x = (z, p), with p the continuation parameter(s). Scaled coordinates x̂ = x/σ, with:
  - σ = (1, 1, 1, 0.1, 0.1, 0.1) for u;
  - σ = 1 for M_t,in;
  - σ = 0.1 for ε and for n.
- **The tangent** is the unit null vector (SVD) of the forward-difference Jacobian with respect to x̂ (step 10⁻⁶).
  - It is oriented to continue the previous tangent (positive dot product).
  - The first tangent points toward increasing ε, or in the requested n direction.
  - A Jacobian that contains a failed engine evaluation rejects the step.
- **Predictor and corrector.** The predictor is x̂ + ds·t. The corrector is `scipy.optimize.root` (hybr, xtol
  10⁻¹², maxfev 800) on the equations plus the plane condition t·(x̂ − x̂_pred) = 0.
  - A step is accepted iff all of the following hold:
    - max |G| < 10⁻⁸;
    - the plane residual is below 10⁻⁸;
    - |x̂_new − x̂_pred| ≤ 0.25 ds;
    - λ_s at the removal scale has the same sign as at the previous point (the **sheet guard**).
- **Step control.** ds starts at 0.05. It halves on every rejection, down to 10⁻⁴, and grows by 1.5 after an
  accepted step, up to 0.5. A path has at most 400 steps.
- **The end POLE** (a verified approach to λ_s = 0) is declared when rejections of any cause drive ds below 10⁻⁴
  and both of these hold:
  - 0 < |λ_s| < 10⁻³ at the last accepted point;
  - |λ_s| decreased over the last 3 accepted points.

  Any other fall below 10⁻⁴, and 400 steps, is the end NUMERICAL.
- **Why "any cause".** On the draft's ε = 0 branch the sheet ends at n = 0.303, with |λ_s| = 3 × 10⁻⁴.
  - Near that end λ_s and λ_hs vanish together (λ_hs²/λ_s ≈ 0.39, λ₀ ≈ −0.36), while M_h falls steeply: from −262
    to −789 GeV over the last five steps.
  - The corrector stops converging with neither sign flips nor engine failures, so rejections of any cause must
    count.
- **Why 10⁻³.** A regular arc (variant R's fitted curve) spends many steps at |λ_s| between 10⁻² and 4.5 × 10⁻³, so
  a looser threshold could label a numerical stall POLE.
- **A fold in parameter p** is a sign change of p's tangent component between accepted steps. It is recorded with the
  values of p on both sides.

### 0.5 Method A: the fitted curve

- **Setup.** Add n as an unknown and the equation (M_h(z) − 125.20)/1 GeV = 0. The parameter is ε.
- **Starts.** Both legs-off fits on the λ_s > 0 sheet:
  - S1, re-solved from Test LD's record;
  - S1′, found by correcting the fitted system at ε = 0 from the ε = 0 branch's grid solution nearest n = 0.456.
- **Ends of a path:**
  - **REACHED:** ε ≥ 1. The point is then corrected at exactly ε = 1 (n and z free; M_h = 125.20; same λ_s sign;
    n ∈ [0.25, 4.0]), and it is a candidate fit;
  - **FOLD-BACK:** after a fold, ε returns below 0. The arc closes on the legs-off plane without reaching ε = 1;
  - **EXIT:** n leaves [0.25, 4.0];
  - **POLE** (verified, as defined in §0.4);
  - **NUMERICAL.**

### 0.6 Method B: the (n, ε) map

1. **The ε = 0 branch.** At ε = 0, continue in n (sheet-guarded) from S1 toward both ends of [0.25, 4.0].
   - At each grid value n_j = 0.25 + 0.05j (76 points) that the path passes, correct at exactly n_j on the same
     sheet. The correction starts from the interpolated point, then from each of the two path points.
   - Failed corrections are recorded.
   - If the branch ends at a verified POLE before reaching a grid n, that n is **NO-SHEET**: the S1 sheet does not
     extend there at ε = 0.
2. **At each n_j with a start**, continue in ε (sheet-guarded, fixed n) from its ε = 0 solution. The point is
   classified:
   - **SOLVED:** ε = 1 is reached (corrected at exactly ε = 1 on the same sheet). Record M_h, M_t, λ_s, λ_hs,
     consistency (a)–(d), f(k_tr) and f(m_R);
   - **FOLDED:** after a fold, ε returns below 0;
   - **POLE:** a verified approach to λ_s = 0 before ε = 1;
   - **UNDECIDED:** anything else (numerical).
3. **Genuine brackets.** Adjacent SOLVED grid points with a sign change of M_h − 125.20 and the same sign of λ_s.
   - Each is refined by brentq in n at ε = 1 (xtol 10⁻⁷), with fixed-n corrections on the same sheet continued from
     the left point. The right end must reproduce the table's M_t to 0.01 GeV.
   - Each root is validated: |M_h − 125.20| < 10⁻³ GeV, and |M_h(n ± 10⁻⁴) − 125.20| < 0.1 GeV.

### 0.7 Controls (all must pass before the label counts)

- **C-P0. Hashes.** This prefix; `ld_run.py`; the engine files pinned by Test LD.
- **C-P1. The augmented system on Test M.**
  - Test M's central point is re-solved by Test M's own rule. With ld_mode in pass-through (LRT content, composite
    carrier, ε = 0), |G| < 10⁻⁶ there.
  - A corrector solve from that point with M_t,in perturbed by +1 GeV returns M_t = 173.52766 ± 10⁻⁴ GeV.
- **C-P2. Legs off.** At ε = 0 the fitted system reproduces S1: n* = 1.4906 ± 10⁻³ and M_t = 178.843 ± 0.01 GeV,
  with |F| < 10⁻⁸.
- **C-P3. Run 3's variant-P points.** At ε = 1 and n = 1.55, 2.0 and 2.5, Method B's solutions reproduce run 3's
  M_t to 0.01 GeV and M_h to 0.1 GeV.
  - A mismatch means another branch was reached. It is recorded, and it fails the control only if C-P4 also fails.
- **C-P4. The decided case R.** Method B's ε-path at n = 1.10, 1.45 and 2.50 in variant R reproduces run 3's
  (M_h, M_t) = (113.42, 172.09), (102.14, 165.24) and (64.81, 150.28) to 0.1 GeV.
- **C-P5. The tangents.** Every tangent is counted: the ε = 0 branch, Method B and Method A. The smallest singular
  value must exceed 10⁻¹⁰ of the largest in at least 95 % of them.
- **C-P6. The disclosed change.** On the S1 trajectory:
  - at ε = 1, the rebound diagnostics equal Test LD's original variant-P diagnostics (m_ν3 to 10⁻¹² relative);
  - at ε = 0.5, the correction factor is exp(−0.5 I_extra), to 10⁻¹².

## 1. Decision rules (variant P; Test LD §4 applied)

- **A genuine fit exists** if a Method A path is REACHED with a validated ε = 1 fit, or Method B finds a validated
  root in a genuine bracket.
  - Fits are ranked in three tiers, then by distance from n = 1.558:
    - consistent;
    - (a) and (b) true;
    - non-perturbative.
  - The best fit decides:
    - non-perturbative ((a) or (b) fails): FAIL;
    - only (c) or (d) fails: INCONCLUSIVE;
    - consistent: **CONSISTENT-FIT**, with the verdict **PENDING (stage 2)**. Test LD's 16 variants are then run
      under a separate frozen addendum, and PASS, FAIL or INCONCLUSIVE follows Test LD §4 exactly.
- **A genuine bracket or a REACHED fit whose refinement or validation fails** makes P INCONCLUSIVE, unless the best
  validated fit is consistent.
- **No genuine bracket and no REACHED fit.** P **FAILS** iff both of the following hold. Otherwise P is INCONCLUSIVE.
  - Method B classifies at least 38 of the 76 grid points as decided: SOLVED, FOLDED, POLE or NO-SHEET.
  - Both Method A paths end structurally: FOLD-BACK, EXIT or POLE.
- **Test LD's verdict after this addendum** combines this P label with R's FAIL from run 3:
  - BROKEN iff P FAILS;
  - PENDING iff P is CONSISTENT-FIT;
  - INCONCLUSIVE otherwise.
  - Any control failure makes it INVALID.

## 2. Secondary records

- **S1.** Method A's full paths: (ε, n, M_t, λ_s, λ_hs, f(k_tr), consistency) at every step, their folds and their
  end labels.
- **S2.** Method B's table: for each n_j, the class, the maximum ε reached, the last λ_s values, and at ε = 1 the
  values M_h, M_t, λ_s, consistency and f(k_tr).
- **S3.** The ε = 0 branch: its ends, its folds, and any failed grid corrections.
- **S4.** Method A on variant R from S1 (information only; its outcome was seen pre-freeze).

## 3. Stated priors (before any computation)

| outcome | prior |
|---|---|
| controls pass | 90 % |
| no genuine fit; P FAIL | 72 % |
| no genuine fit; INCONCLUSIVE | 12 % |
| a fit exists but is non-perturbative or inconsistent | 12 % |
| a consistent fit | 4 % |

- **Why.**
  - Run 3 has λ(M_t) between −6.0 and −7.7 wherever P solves.
  - R's fitted curve folds back before ε = 1.
  - P adds the Q leg, which drags y_t further.

## 4. What the outcomes mean

- **P FAIL (so Test LD BROKEN).** With a renormalisable, PS-covariant Majorana carrier, the multiple-point model of
  Test M has no Higgs-mass fit on the physical sheet, in either variant. Test M's success needs the
  non-renormalisable singlet stand-in.
- **A consistent P fit.** The parity variant might rescue Test M in the hybrid, pending stage 2's variants.
- **INCONCLUSIVE.** The continuation cannot settle P. The physics trend (λ(M_t) ≪ 0) stays the evidence.

(Results follow below; nothing above this line was edited after the run.)


## Results (28 September 2026)

**Verdict under the frozen rules (run 1): P INCONCLUSIVE, so Test LD INCONCLUSIVE.**
- Method B decided only 6 of 76 grid points.
- For 33 points the ε-path crossed ε = 1, but the final correction at exactly ε = 1, started from the overshoot
  point, ended in an engine failure.

**After one declared numerical deviation (run 2): P FAIL, so Test LD BROKEN.**
- Run 2 landed those 33 paths on ε = 1 from the point interpolated between the last two path points, which bracket
  ε = 1.
- Method B then decided 39 of 76 points, with no genuine bracket, and both Method A paths ended FOLD-BACK.
- Every control passes in both runs.

### Files, hashes, runs

- **Protocol prefix** `b7e663dfb12f7c196054ffa052a316b527cea6d81a369806999f64d6a6519293`, checked at start-up in both
  runs (PASS). `ld_run.py` (`0c10bc35…af70`) and the engine pins match (PASS).
- **Run 1** (18 819 s; the slow ε-paths took most of it):
  - script `results/ldp_run_run1_script.py` (sha256 `45c78c74…d720`);
  - log `results/ldp_run_run1_output.txt`, record `results/ldp_run_run1.json`.
- **Run 2** (2008 s):
  - script `scripts/ldp_run.py` (sha256 `e6fa50f8…f92c`);
  - log `results/ldp_run_run2_output.txt`, records `results/ldp_run_run2.json` and `results/ldp_run.json`.

### Deviation (run 2)

- **D1.** In `eps_path_at_n`, the ε = 1 landing is attempted from the point interpolated linearly (in scaled
  coordinates) between the last two accepted path points, then from the last point below ε = 1, and only then from
  the overshoot point.
- **Scope.** Only the P grid points whose run-1 path reached ε ≥ 1 without a SOLVED landing are re-run: 33 points,
  n = 1.35–2.90 and 3.00. The paths are deterministic, so every other class is taken from run 1:
  - the SOLVED point n = 2.95;
  - the POLE and NO-SHEET points;
  - the slow UNDECIDED paths.
- **Unchanged.** The model, the equations, the sheet guard and the decision rules.

### Controls (both runs: all PASS)

| control | result |
|---|---|
| C-P0 | prefix and pins |
| C-P1 | Test M's point: \|G[:6]\| 1.7 × 10⁻⁸, \|G[6]\| 2.9 × 10⁻⁸; from M_t,in + 1 GeV the corrector returns 173.527657 GeV |
| C-P2 | legs-off fit S1: n* = 1.49060, M_t = 178.8429 GeV, \|F\| 1.4 × 10⁻¹³ |
| C-P3 | run 3's P points at n = 1.55, 2.0 and 2.5: run 1 no match (landing failures, tolerated because C-P4 passed); run 2 matched to (0.0, ≤ 10⁻⁴) GeV |
| C-P4 | run 3's R points at n = 1.10, 1.45 and 2.50, reproduced to 0.0 GeV by ε-continuation at fixed n |
| C-P5 | rank-deficient tangents: 0 of 17 070 (run 1), 0 of 3180 (run 2) |
| C-P6 | the rebound diagnostics equal Test LD's at ε = 1 (relative 0.0); the factor is exp(−0.5 I) at ε = 0.5 (deviation 0.0); I_extra = 0.1603 |

### The ε = 0 branch and the second legs-off fit

- **From S1**, the sheet-guarded branch reaches n = 4.03 upward. Downward it ends at a verified pole at n = 0.3031
  (|λ_s| = 3.0 × 10⁻⁴).
  - 74 grid starts, with no failed corrections and no folds.
  - n = 0.25 and 0.30 are NO-SHEET.
- **S1′** (ε = 0): n* = 0.456174, M_t = 198.520 GeV, λ_s = +0.0045, f(k_tr) = 1.046. It is consistent.

### Method A: the M_h = 125.20 GeV curve (variant P)

- **From S1:** FOLD-BACK after 75 steps. ε rises to **ε_max = 0.3634** (at n = 1.037, M_t = 177.2 GeV), then falls
  back and returns to ε = 0 at S1′.
- **From S1′:** the same arc, traversed in the opposite direction (the same fold, at ε = 0.3634).
- **Along the arc:** M_t ≥ 174.5 GeV (its minimum is at ε = 0.25, n = 1.30), consistent, with f(k_tr) ≈ 1.2–1.5.
  But ε < 1 there, so these points are not the model.
- **So the fitted curve connected to the legs-off fits never reaches the covariant model.** The Higgs-mass fit
  disappears once the covariant legs are switched on to 36 % of their strength.
- **Record S4, variant R from S1:** FOLD-BACK too, with its fold at ε_max = 0.863. So R's fit disappears at 86 % of
  the leg strength, in line with Test LD's R FAIL.

### Method B: the (n, ε) map at ε = 1 (variant P, run 2's table)

| class | grid points | detail |
|---|---|---|
| SOLVED | 34 (n = 1.35–3.00) | M_h from −2808 to −3734 GeV (λ(M_t) ≈ −5.9 to −7.8), M_t = 148.0 → 127.5 GeV; λ_s = +0.016 to +0.043; f(k_tr) ≈ 1.19–1.20 (perturbative); consistency (c) fails (λ_h < 0 on the PS segment) |
| POLE | 3 (n = 0.35, 0.40, 0.45) | the ε-path reaches λ_s → 0 at ε = 0.06, 0.33 and 0.42 |
| NO-SHEET | 2 (n = 0.25, 0.30) | beyond the ε = 0 pole |
| UNDECIDED | 37 (n = 0.50–1.30 and 3.05–4.00) | slow paths: 400 steps or ds < 10⁻⁴ with λ_s small and nearly constant; ε_max = 0.50–0.99 (low n) and 0.90–0.996 (high n) |

- **No genuine bracket.** M_h − 125.20 has the same sign (negative, by about 3000 GeV) at every SOLVED point.
- **Decided:** 39 of 76 (≥ 38).

### Label and verdict

- **P: FAIL** by §1. There is no genuine bracket or fit; Method B decided 39 of 76; and both Method A paths end
  FOLD-BACK (structural).
- **Test LD: BROKEN** (R FAIL from run 3, P FAIL here), after the declared numerical deviations of Test LD's runs 3–4
  and of this addendum's run 2.
- **The frozen-rule verdict of this addendum's run 1** was INCONCLUSIVE, from the landing failures.

### What it means

- **The Higgs-mass fit does not survive the covariant Majorana carrier.**
  - With the renormalisable, PS-covariant (10,1,3) Majorana coupling, the multiple-point model of Test M has no
    M_h = 125.20 GeV solution on the physical sheet, in either the one-leg variant (R) or the parity variant (P).
  - The fitted curve that starts at the legs-off fits turns back at 36 % (P) or 86 % (R) of the leg strength.
  - Where the full model solves, P has a deeply negative light-Higgs quartic, λ(M_t) ≈ −6: no electroweak vacuum.
    Its M_t is 128–148 GeV.
- **So Test M's success depends on its singlet stand-in** for the Majorana coupling (the non-renormalisable (4,1,2)
  composite reading). In the KK + finite hybrid, where the carrier must be the (10,1,3), the programme has no
  top-mass prediction.
- **Remaining caveat.** 37 grid points at n = 0.50–1.30 and 3.05–4.00 stayed undecided. A solution disconnected from
  both the legs-off fits and the solved branch is not excluded there. On the points reached, the trend is monotone:
  λ_s → 0 toward low n, and M_h ≪ 0 at high n.
