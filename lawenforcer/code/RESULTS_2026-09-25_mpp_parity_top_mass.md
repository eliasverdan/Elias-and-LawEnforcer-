# Test M: the multiple-point prediction of the top mass, with parity — frozen protocol (25 September 2026)

*Written at the author's request on 25 September 2026 ("do step 1") and frozen at creation. Everything above the
marker line at the end of this protocol is frozen. Results are appended below it; deviations from the protocol are
recorded there as deviations, and the verdict under the frozen rules is always reported first.*

## 0. Purpose, rules and inputs

### 0.1 Why this test, and what is already known

- **The live lead.** On 24 Sep the Planck-scale protocol (`RESULTS_2026-09-24_planck_scale_tests.md`) tested the
  multiple-point principle (MPP):
  - all quartics vanish at k_tr = M̄_Pl, and so does the beta function of the light-Higgs quartic.
  - With n ≡ y_ν²/y_t² = 1 at m_R that model is DEAD (M_t = 179.4, M_h = 140.4 GeV).
  - A supplementary check, *not pre-registered*, fitted n to M_h = 125.20 GeV. It found n* = 1.462 and
    **M_t = 173.26 GeV** (measured: 172.57 ± 0.29).
  - That record says, in its own words, that a real test "needs its own frozen protocol and a prediction that has not
    yet been looked at".
- **What is new here.** Two things established on 24 Sep (`RESULTS_2026-09-24_adjoint_parity_tests.md`) change the
  model:
  - **Parity (LR, CONSISTENT).** The fibre's Pin parity can be an exact symmetry of the internal theory. With it the
    PS-phase content is left–right symmetric, so g_L = g_R holds throughout, and m_R is fixed by the Standard-Model
    couplings alone.
  - **The vacuum sector (J, MODEL-BUILDING).** A heavy (1,1,3) triplet, with its parity partner (1,3,1), is what makes
    the declared vacuum dynamical. It belongs in the running.

  The top mass of this parity-completed model has **not** been computed. That is this protocol's prediction.
- **Its limits, stated now.**
  - The model is the sibling of the one that gave 173.26 GeV, so this is not a blind first look at the MPP idea.
  - It tests whether the lead survives the structure the construction now supplies (parity) and the vacuum sector it
    needs, under rules fixed in advance.

### 0.2 Rules

1. **Freezing.** Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker
   line).
2. **Files.**
   - Scripts: `scripts/mp_*.py`, each checking this protocol's frozen-prefix hash at start-up.
   - Logs: `results/mp_*_runN_output.txt`, one per run; failed runs are kept.
   - Records: `results/mp_*.json`.
3. **Imported code.**
   - `scripts/pt_engine.py` (sha256 `726a5fa3…7777`), imported unchanged; its start-up check is not called.
   - `scripts/pl_common.py` (sha256 `d3e794ce…`), imported unchanged, including its run-time rebinding of the engine's
     upper start; its `startup()` is not called.
   - `scripts/jl_common.py`, imported unchanged, for `swap_content` only; its `startup()` is not called.
4. **Variants.** A variant that is not in §4 may be reported, but it cannot change a verdict.
5. **Reporting.** Every verdict states the numbers it rests on.

### 0.3 Inputs

- **Standard-Model inputs.** §0 of the 24 Sep predictive protocol, unchanged:
  - PDG 2024 masses and α_s;
  - Buttazzo et al.'s NNLO formulas (55) and (57)–(60) at μ = M_t, and their inversion;
  - M̄_Pl = 2.435 × 10¹⁸ GeV.
- **Neutrino target.** m₃ = 0.050 eV (normal ordering, m₁ → 0), using A.1's aligned third-family estimate. Variation:
  0.058 eV.

## 1. Model M (primary)

- **Gauge group and fermions.** SU(4) × SU(2)_L × SU(2)_R, with three families of 16.
- **Scalars in the PS phase** (content "LRT"). In the engine's complex-multiplet bookkeeping:

  ```
  [('1','2','2',1), ('4','1','2',1), ('4','2','1',1), ('1','1','3',½), ('1','3','1',½)]
  ```

  - The complex bidoublet Φ (1,2,2) and X_R ≡ Δ (4,1,2), as in A.1. X_R carries the declared ν_R-line vacuum.
  - X_L (4,2,1), X_R's parity partner, with no vacuum value.
  - The real triplets T_R (1,1,3) and T_L (1,3,1).

  All the heavy states are removed at the matching scale, as in A.1.
- **Parity.** The content is left–right symmetric, so b_L = b_R and b_LL = b_RR at two loops. With g_L = g_R at Λ,
  g_L = g_R on the whole PS trajectory.
- **Tracked couplings.** A.1's reduced set: g₄, g_L, g_R, y_t, y_ν, f, λ_h, λ_hs, λ_s. The new multiplets enter the
  gauge running only.
  - Why this is a consistent truncation at leading order: their quartics vanish at k_tr under the same principle, and
    their portals reach λ_h only at second order.
- **Declared zero couplings.** Each of the following would add a free tree-level threshold at m_R:
  - the trilinear X_L†ΦX_R (no type-II neutrino mass);
  - the cubic tr(TΦ†Φ) (no tree-level triplet threshold for the light Higgs).
- **Boundary conditions at k_tr = M̄_Pl.** λ_h = λ_hs = λ_s = 0, and β_λh(k_tr) = 0 (A.1's one-loop PS beta
  function).
  - With g_L = g_R = g_w this reads 6y_t⁴ + 2y_ν⁴ = 3g_w⁴, i.e. y_t = g_w (3/(6 + 2n_k²))^{1/4} with n_k the Dirac
    ratio at k_tr.
- **Unknowns and conditions.** As Q (`pl_common.solve_Q`).
  - Unknowns: ln m_R, ln(Λ/m_R), α_U⁻¹, and y_t, y_ν, f at Λ.
  - Conditions: the three SM gauge couplings at M_t; β_λh(k_tr) = 0; n(m_R) = n; m_ν3^min = 0.050 eV.
  - M_t self-consistency: the SM input couplings at μ = M_t are evaluated at the predicted M_t, iterated.
- **The one fitted parameter.** n is fitted to M_h = 125.20 GeV.
  - Search: the bracket [1.30, 1.65], widened by 0.15 on each side up to six times.
  - If that fails, a grid n ∈ {0.25, 0.5, …, 4.0}, then brentq (xtol 10⁻⁶).
  - n* must lie in [0.25, 4.0].
- **The prediction.** M_t^pole(n*).

### 1.1 Consistency (pre-registered; it applies to the central fit and to every variant)

A fit is CONSISTENT iff all four hold:
- **(a)** The conditions are solved (residuals below 10⁻⁸), with f ∈ (0, √(4π)) at k_tr and where f is defined (at
  m_R; at M_N in W4).
- **(b)** Every coupling is perturbative on [M_t, k_tr] (the engine's criterion).
- **(c)** λ_h ≥ 0 on [m_R, k_tr]: the MPP's second vacuum must be a degenerate minimum, as in Q.
- **(d) New.** λ_s > 0 at the scale where the singlet is removed (the matching scale; its own mass in W4). Otherwise
  the declared vacuum does not exist and the tree Schur complement λ_h − λ_hs²/λ_s is undefined.
  - Why it is added: the sibling's matching variant at m_R/3 had λ_s(m_R) = −0.028 yet passed (a)–(c), and it alone
    set that check's 3.15 GeV uncertainty.

## 2. Secondary records (not decisive)

- **S1.** The Q scan at n ∈ {1.0, 1.25, 1.5, 1.75, 2.0}: M_h(n) and M_t(n).
- **S2.** At n*:
  - the scales m_R, Λ and g, and the heavy spectrum;
  - y_t, y_ν and f at k_tr and at m_R;
  - λ_s and λ at the matching scale;
  - the Standard-Model λ zero crossings;
  - M_N;
  - the check of the parity MPP identity y_t(k_tr) = g_w (3/(6 + 2n_k²))^{1/4}.
- **S3.** The sibling (content "composite", no parity) refitted by the same code path, and the difference
  M_t(M) − M_t(sibling).
- **S4.** Δ_th including the inconsistent variants.
- **Open, not computed.** The Planck-zero condition also sets the left–right cross couplings ρ and ρ′ to zero at k_tr.
  Whether running regenerates ρ > 2λ_eff at m_R, which the one-sided vacuum needs (LR.2), is not computed. The vacuum
  stays declared, as in Q and VA.

## 3. Controls (all must pass before the verdict counts)

- **K-M0.** Hashes: this protocol's frozen prefix, the engine `726a5fa3…`, `pl_common` `d3e794ce…`.
- **K-M1.** With the composite content and n = 1, the code path reproduces the frozen Q central point (M_t = 179.37,
  M_h = 140.41 GeV), within 0.01 GeV each.
- **K-M2.** With the composite content, the fit reproduces the supplementary sibling: n* = 1.46204 within 10⁻⁴, and
  M_t = 173.265 GeV within 0.01 GeV.
- **K-M3.** Parity and the swap:
  - the content swap with the composite list unchanged is exact;
  - with LRT, |g_L − g_R| < 10⁻¹² at the matching scale;
  - the one-loop b of LRT is exactly (−10, −2, −2).
- **K-M4.** At K-M2's point, the Q identity holds at k_tr: 6y_t⁴ + 2y_ν⁴ = (3/8)[2g_L⁴ + 2g_R⁴ + (g_L² + g_R²)²], to
  10⁻⁸ relative.

## 4. Variation set (defines Δ_th)

Each variant re-fits n* to M_h = 125.20 GeV and recomputes M_t.

| variant | change |
|---|---|
| W1a, W1b | k_tr = M̄_Pl/10 and 10 M̄_Pl |
| W2 | PS gauge running at one loop |
| W3a, W3b | matching at m_R/3 and 3m_R |
| W4 | s and N removed at their computed masses |
| W5 | SM running at three loops |
| W6a, W6b | α_s = 0.1171 and 0.1189 |
| W7a, W7b | the ± theory terms of Buttazzo eqs. (55) and (57) at their signed extremes |
| W8 | neutrino target 0.058 eV |
| W10 | content LR0: parity completion only, without the triplets |
| W11 | content LR: LRT plus the (15,1,1) adjoint |

- **Δ_th(M_t)** = max |M_t,variant − M_t,central| over the CONSISTENT variants. Inconsistent variants, and variants
  without a fit in [0.25, 4.0], are reported and excluded.
- **Robustness cap.** If more than 3 of the 14 variants are inconsistent or have no fit, the verdict is INCONCLUSIVE.

## 5. Decision rules

- **M-T.**
  - **PASS** if the central fit exists and is CONSISTENT, the cap is respected, Δ_th ≤ 5 GeV, and
    |M_t^pred − 172.57 GeV| ≤ 2 × 0.29 GeV + Δ_th.
    - **PASS-SHARP** if moreover Δ_th ≤ 1 GeV.
    - **PASS-WEAK** otherwise.
  - **FAIL** if the central fit exists and is CONSISTENT, the cap is respected, Δ_th ≤ 5 GeV, and the deviation exceeds
    the bound. Also FAIL if no n* exists in [0.25, 4.0] for the central content.
  - **INCONCLUSIVE** otherwise: the central fit is inconsistent, the cap is exceeded, or Δ_th > 5 GeV.
- **The M verdict.** ALIVE if M-T PASS, DEAD if FAIL, INCONCLUSIVE otherwise.

## 6. Stated priors (before any computation)

- **Drafting estimate** (back of the envelope; not computed).
  - Parity with the triplets changes b_L from −3 to −2 and b_R from −7/3 to −2.
  - Over the 10.9 e-folds from m_R to M̄_Pl, g_L and g_R come out about 1.7 % larger at k_tr.
  - The MPP's gauge side then rises by about 6 %, and y_t(k_tr) by about 1.4 %.
  - Larger gauge couplings also make y_t grow faster on the way down.
  - Both push M_t up from the sibling's 173.26 GeV. The refit of n and the IR focusing of y_t pull the other way, by
    an unknown amount.
- **Priors:**

  | outcome | prior |
  |---|---|
  | controls pass | 90 % |
  | M-T PASS | 35 % (PASS-SHARP 25 %) |
  | M-T FAIL | 45 % |
  | INCONCLUSIVE | 20 % |

## 7. What the outcomes mean

- **ALIVE.** The construction's kinematics, plus three declared additions, give one prediction that agrees with
  experiment:
  - parity (derived from the fibre, adopted as exact);
  - the triplet vacuum sector (test J);
  - the MPP at the Planck scale.

  One parameter (n, a 126-type Dirac admixture) is fitted to M_h, and M_t is predicted.
  - PASS-SHARP would be the programme's first sharp quantitative success.
  - It would still not derive the vacuum, the family number, flavour, or the MPP itself.
- **DEAD.** The MPP lead does not survive the structure the construction supplies. The top mass then stays an input.
- **INCONCLUSIVE.** The model is too sensitive to its thresholds for this test to decide. What is needed is threshold
  matching beyond tree level, not a new principle.

(Results follow below; nothing above this line was edited after the run.)


## Results (appended 25 September 2026, after the runs)

- **Scripts:** `scripts/mp_common.py`, `mp_controls.py`, `mp_run.py`. Each checks the frozen prefix hash
  (`b0f5356e…ba3f`), the engine hash (`726a5fa3…`) and the `pl_common` hash (`d3e794ce…`) at start-up, and all pass.
- **Logs:** `results/mp_controls_run1_output.txt` and `results/mp_run_run1_output.txt`.
- **Records:** `results/mp_controls.json` and `results/mp_run.json`.
- **Deviations from the protocol:** none. The pre-registered grid fallback of §1 was used for W3a and W3b, whose
  bracket searches failed.

### Verdict under the frozen rules: M-T PASS-SHARP, so M is ALIVE

| | value |
|---|---|
| n* (fitted to M_h = 125.20 GeV) | 1.55834 |
| **M_t^pred** | **173.528 GeV** |
| measured | 172.57 ± 0.29 GeV |
| deviation | 0.958 GeV |
| Δ_th(M_t) (largest: W1b) | 0.721 GeV |
| bound 2 × 0.29 + Δ_th | 1.301 GeV |
| excluded variants | 3 of 14: W3a (d), W3b (no fit), W4 (c). The cap is 3, so it is **met exactly** |
| label | PASS (deviation ≤ bound), SHARP (Δ_th ≤ 1 GeV) |

### Controls: all PASS

- **K-M0.** Hashes: PASS.
- **K-M1.** The frozen Q central point is reproduced to 3 × 10⁻⁸ GeV (M_t = 179.3696, M_h = 140.4125 GeV).
- **K-M2.** The sibling fit is reproduced: n* = 1.462042 (deviation 2 × 10⁻⁶) and M_t = 173.2649 GeV
  (deviation 5 × 10⁻⁵ GeV).
- **K-M3.**
  - The swap with an unchanged list is exact.
  - LRT's one-loop b is (−10, −2, −2).
  - The two-loop L/R symmetry defect is 0.
  - |g_L − g_R| = 0 at the matching scale and at k_tr.
- **K-M4.** The Q identity holds at k_tr to 1.2 × 10⁻¹⁵.

### The central fit (content LRT)

- **Solution:** n* = 1.55834, M_h = 125.2000 GeV, **M_t = 173.5277 GeV**.
- **Scales:** m_R = 4.431 × 10¹³ GeV, Λ = 9.766 × 10¹⁴ GeV, g = 0.53513; M_N = 1.479 × 10¹⁴ GeV;
  m_ν3^min = 0.0500 eV (the target).
- **Consistency (a)–(d):** all hold.
  - f(m_R) = 0.903 and f(k_tr) = 0.865.
  - λ_s at the matching scale = +0.1585.
  - min λ_h on [m_R, k_tr) = +1.2 × 10⁻⁸.
  - min λ_s on the PS trajectory = +2.2 × 10⁻⁴; the PS potential is bounded.
- **At k_tr:** g₄ = 0.47196, g_L = g_R = 0.52133, y_t = 0.37139, y_ν = 0.48145, f = 0.86518, n_k = 1.68056.
  - The parity MPP identity g_w (3/(6 + 2n_k²))^{1/4} = 0.371387 equals y_t(k_tr) = 0.371387.
- **At the matching scale:** g₄ = 0.56825, g_L = g_R = 0.54086, y_t = 0.46381, y_ν = 0.57899, λ_h = 0.00690,
  λ_hs = 0.05865, λ_s = 0.15855.
  - The light quartic after the tree Schur complement is λ(m_R) = −0.01479.
- **Standard-Model λ.** It crosses zero once, at 2.33 × 10⁹ GeV: it is negative on (2.3 × 10⁹ GeV, m_R). See the
  referee notes.

### S1: the LRT scan

| n | 1.00 | 1.25 | 1.50 | 1.75 | 2.00 |
|---|---|---|---|---|---|
| M_h (GeV) | 143.09 | 135.43 | 127.15 | 118.86 | 110.90 |
| M_t (GeV) | 180.71 | 177.65 | 174.32 | 170.90 | 167.51 |

Along this one-parameter line, dM_t/dM_h ≈ +0.40. So a Higgs mass 1 GeV higher would move the predicted top mass
0.4 GeV up.

### The variation set

| variant | n* | M_t (GeV) | shift (GeV) | status |
|---|---|---|---|---|
| W1a (k_tr/10) | 1.4305 | 172.942 | −0.586 | consistent |
| W1b (10 k_tr) | 1.6412 | 174.249 | **+0.721** | consistent |
| W2 (PS gauge one loop) | 1.5500 | 173.504 | −0.024 | consistent |
| W3a (matching m_R/3) | 1.9138 | 170.017 | (−3.511) | **excluded, (d):** λ_s(matching) = −0.034 |
| W3b (matching 3m_R) | — | — | — | **excluded, no fit:** no Q solution for n ≥ 0.75; M_h − 125.20 = +34.1 and +28.9 at n = 0.25 and 0.5 |
| W4 (s and N at their masses) | 1.6001 | 173.355 | (−0.173) | **excluded, (c):** λ_h < 0 in the PS range (see the notes) |
| W5 (SM three loops) | 1.5606 | 173.641 | +0.113 | consistent |
| W6a (α_s 0.1171) | 1.5455 | 173.147 | −0.381 | consistent |
| W6b (α_s 0.1189) | 1.5712 | 173.909 | +0.381 | consistent |
| W7a | 1.5542 | 173.502 | −0.026 | consistent |
| W7b | 1.5625 | 173.554 | +0.026 | consistent |
| W8 (m₃ = 0.058 eV) | 1.5558 | 173.840 | +0.312 | consistent |
| W10 (LR0: no triplets) | 1.5286 | 173.446 | −0.082 | consistent |
| W11 (LR: with the (15,1,1)) | 1.5695 | 173.559 | +0.031 | consistent |

- **Δ_th.** It is 0.721 GeV (W1b) over the consistent variants.
- **S4.** Including the inconsistent variants with a fit, Δ_th would be 3.511 GeV (W3a). The bound would then be 4.09
  GeV: still PASS, but WEAK.

### S3: the sibling

- The sibling (composite content, no parity) gives n* = 1.46204 and M_t = 173.2649 GeV.
- Model M gives n* = 1.55834 and M_t = 173.5277 GeV, so M_t(M) − M_t(sibling) = **+0.263 GeV**.
- **Decomposition.**
  - At fixed n = 1.5, parity with the triplets raises M_t by +1.59 GeV (174.32 against 172.73) and M_h by +3.24 GeV
    (127.15 against 123.91).
  - The drafting estimate had predicted a rise of about 1–2 GeV.
  - The refit to M_h raises n by 0.096, which gives most of it back.

### Referee notes (orchestrator)

1. **The robustness cap is met exactly, not comfortably.**
   - Both matching-scale variants fail: at m_R/3 the singlet quartic turns negative, and at 3m_R no solution exists.
   - The sibling showed the same pattern: W3a with λ_s = −0.028, W3b with no fit.
   - The model is sensitive to where the heavy states are removed at tree level, because the MPP leaves λ_s small at
     m_R.
   - The PASS depends on the pre-registered rule (d), which excludes a variant whose declared vacuum does not exist.
     Counting W3a anyway gives PASS-WEAK (S4).
2. **W4's exclusion is a technicality.**
   - With s removed at its own mass, M_s > m_R, the negative light quartic λ_h − λ_hs²/λ_s ≈ −0.014 lies inside the PS
     range that check (c) inspects.
   - In the central run the same negative light quartic sits just below m_R, in the SM phase, where (c) does not look.
   - W4's shift (−0.17 GeV) would not change Δ_th.
3. **The electroweak vacuum is metastable.**
   - The SM quartic is negative on (2.3 × 10⁹ GeV, m_R): the tree threshold of the heavy singlet makes λ(m_R) < 0.
   - The PS-phase potential is bounded (λ_hs > 0), so the deeper region is confined to field values between about
     10⁹ GeV and the PS scale.
   - The frozen rules record this; it is not a criterion.
   - It sits uneasily with the multiple-point principle's premise that the electroweak and Planck-scale vacua are the
     degenerate deepest ones. As implemented here (λ = β_λ = 0 at k_tr), the principle is a local condition at k_tr.
     It does not exclude a deeper intermediate region.
   - The Standard Model itself is metastable at these top masses, and the sibling had the same feature
     (λ(m_R) = −0.013).
4. **Credit.**
   - The Standard Model alone under the same condition at M̄_Pl gives M_t = 172.47 GeV and M_h = 128.58 GeV (the
     Planck protocol's S2): two predictions, with a 3.4 GeV Higgs miss.
   - Model M spends one parameter (n) on M_h and predicts M_t within 0.96 GeV.
   - What the construction contributes: the PS content, parity (which fixes m_R), the heavy-singlet threshold that
     lowers M_h, and the 126-type admixture n.
5. **The theory uncertainty is dominated by the transition scale.** k_tr = M̄_Pl/10 to 10 M̄_Pl moves M_t by −0.59 to
   +0.72 GeV. Using the non-reduced Planck mass (1.22 × 10¹⁹ GeV = 5 M̄_Pl) would move it by about +0.5 GeV.

### What this does and does not show

- **It does show:** the parity-completed model, with the triplet vacuum sector and the multiple-point condition at the
  Planck scale, reproduces both the Higgs and top masses with one fitted parameter.
  - The top mass comes out 0.96 GeV high, against a 1.30 GeV allowance. That is 1.2σ, combining Δ_th and the
    experimental error in quadrature.
  - This is the first completion in the programme to pass a pre-registered top-mass test. Test A failed by 9.2 GeV; Q
    at n = 1 by 6.8 GeV.
- **It does not show:**
  - that the construction *predicts* the top mass: the MPP is an added principle, and n is fitted;
  - that the model is robust to its heavy thresholds: the cap is met exactly;
  - that the multiple-point premise is respected globally: the vacuum is metastable;
  - anything about the vacuum shape, the family number or flavour.

### Stated priors against outcomes

| item | stated prior | outcome |
|---|---|---|
| controls pass | 90 % | PASS |
| M-T PASS | 35 % (SHARP 25 %) | PASS-SHARP |
| M-T FAIL | 45 % | — |
| INCONCLUSIVE | 20 % | — (the cap is met exactly) |
