# The finite-Higgs hybrid: spectral Higgs relations with Kaluza–Klein gauge kinetic terms — frozen protocol (27 September 2026)

*Written at the author's request ("then the higgs test"), after `RESULTS_2026-09-27_hybrid_kk_finite.md` (label
GEOMETRIC HIGGS OBSTRUCTED).*

*How this protocol was made.*
- An independent adversarial review read the draft before freezing, and its fixes are folded in:
  - the engine-native parametrisation;
  - a plumbing control that exercises the new code;
  - a Λ ≤ M̄_Pl cap on the 1/b variant;
  - the full variation set;
  - grid endpoints and refinement;
  - a corrected claim (a);
  - an honest reading of ALIVE.
- **Disclosure.** The referee's prototype of the draft model previewed the outcome. With the 1/a cutoff there is no n*
  for φ < 0.39, and M_t(n*) falls monotonically from 201.7 GeV to 186.2 GeV at φ = 1. The 1/b variant gives M_t ≥ 188 GeV
  for Λ ≤ M̄_Pl. The changes above are methodological. None of them moves a threshold toward or away from that outcome.
- The protocol was frozen before any computation of it. Everything above the marker line at the end is frozen. Results
  are appended below it.

## 0. Purpose, rules and inputs

### 0.1 The question

- **The fallback.**
  - The hybrid test found that fields on the null-direction space N cannot supply a light Majorana Higgs.
  - The fallback is a finite Higgs sector: inner fluctuations of D_F, with the spectral action at a cutoff Λ.
  - The gauge kinetic terms then get two contributions: the spectral one, S = 1/g_S², and the Kaluza–Klein one, K_i.
- **Test A** (predictive tests, 24 Sep). It is the same model with S alone and unified couplings. It failed:
  M_t = 181.74 GeV once M_h is fitted.
- **Q.** Does the Kaluza–Klein contribution rescue the finite-Higgs model, or make it worse?

### 0.2 Model

- **Content and running.** Test A's primary model, unchanged: the composite content with a complex bidoublet,
  Δ ∈ (4,1,2) and three families. `pt_engine.py` is used unchanged for the RG, the matching, the pole inversion and the
  diagnostics.
- **Gauge kinetic terms at Λ.**
  - 1/g_i²(Λ) = S + K_i, with K₄ = (M̄_Pl a)²/6 and K_L = K_R = (M̄_Pl b)²/4. These are the flux-corrected
    Kaluza–Klein relations of `RESULTS_2026-09-27_kk_thresholds.md` 0.2(a).
  - Hence g_R(Λ) = g_L(Λ). The spectral share S = 1/g_S² is common to all three factors: the Dynkin traces over a 16
    are equal.
- **Spectral relations at Λ, with g → g_S.** y_t = 2g_S/√(3+n), y_ν = √n y_t, f = 2g_S,
  λ_h = 4g_S²(3+n²)/(3+n)², λ_hs = 8g_S²n/(3+n) and λ_s = 8g_S².
- **The cutoff and the parametrisation** (engine slots x = (ln m_R, ln(Λ/m_R), x₃); the rebound upper_start does the
  rest).
  - **Primary, Λ = 1/a.** x₃ = 4π/g_L(Λ)², with g_R = g_L, and 1/g₄² = S + M̄_Pl²/(6Λ²) computed in the start.
  - **Variant, Λ = 1/b.** x₃ = 4π/g₄(Λ)², with 1/g_L² = 1/g_R² = S + M̄_Pl²/(4Λ²).
- **The free parameter.**
  - S ∈ [S_min, S_max], with S_min = 2/π from perturbativity (λ_s(Λ) = 8g_S² ≤ 4π).
  - Primary: S_max = 1/g_L(Λ)² at the point where K_L = 0 (b → 0), found at n = 2.
  - Variant: S_max^b = S at Λ = M̄_Pl (the cap), found at n = 2.
  - Grid: φ = (S − S_min)/(S_max − S_min) ∈ {0.02, 0.15, 0.3, 0.5, 0.7, 0.85, 0.98, 1.0}.
  - If M_t − 172.57 GeV changes sign between adjacent points that both have n*, the crossing is refined by brentq in φ.
  - n is fitted to M_h = 125.20 GeV in [0, 3] at every point. The scan in n uses continuation guesses, and brentq
    handles each sign change.

### 0.3 Pre-registered analytic claims (by hand, before any computation)

- **(a) Boundary values.** At fixed Λ, g_S ≥ max g_i(Λ) (with equality for g_L at φ = 1 in the primary). So the
  spectral boundary values are at least those of the pure-spectral model at that Λ. Compared with test A itself, g_S is
  larger only for S < 1/g_A², i.e. φ ≲ 0.92.
- **(b) The cutoff.** Λ ≈ 5 × 10¹⁷ to 1.2 × 10¹⁸ GeV (primary), far above test A's 1.2 × 10¹⁵ GeV. The longer PS
  running raises y_t toward the infrared.
- **Expectation:** M_t^pred ≳ 185 GeV wherever n* exists. Label DEAD.

### 0.4 Rules

1. **Freezing.** The sha256 of the prefix up to and including the marker is checked by `scripts/hfh_run.py`.
2. **Files.** Logs `results/hfh_run_runN_output.txt`, one per run, with failed runs kept; record `results/hfh_run.json`.
3. **Code.**
   - pt_engine is imported unchanged, hash-checked (726a5fa3…), and its startup() is not called.
   - The original upper_start is stored before any rebinding.
   - The hybrid start replaces `upper_start` at run time, the mechanism pl_common uses.
   - E.gauge_fit and E.evaluate are used with explicit guesses. A scan written here passes the guesses through.
   - out['g'] from the engine is g_L (or g₄) here, not g_S. g_S is recorded separately.
4. **Tolerances.** Gauge-fit residual 10⁻⁸; n* by brentq to 10⁻⁹.
5. **Pole inversion.** M_t more than about 5 GeV from 173.34 comes from Buttazzo's linearised inversion. Such values are
   indicative in size, not in their last GeV.

### 0.5 Tests

- **K0, control.** The engine's own test-A path reproduces n* = 1.9785 and M_t = 181.74 GeV (to 0.01 GeV).
- **K1, the new code path.**
  - Release the tie and fix Λ = Λ_A and g_S = g_A (test A's central values).
  - Fit (ln m_R, 4π/g₄², 4π/g_L²) with g_R = g_L, at n = n_A*.
  - It must return g₄ = g_L = g_A to 10⁻⁹, m_R = m_R,A to 10⁻⁹ relative, and test A's M_t and M_h to 10⁻⁶ GeV.
- **K2, at every solution.** The tie holds (Λ·a = 1, or Λ·b = 1 in the variant) to 10⁻¹⁰, and g_S ≥ max g_i(Λ)
  (K_i ≥ 0).
- **K3.** At φ = 1 (primary), K_L = 0 to 10⁻¹⁰.
- **H-T, the top–Higgs relation.**
  - For each grid point and cutoff choice, record: n*, M_t^pred, Λ, a, b, a/b (and whether a/b < √(5/3)), m_R and g_S.
  - Also record perturbativity and boundedness, the edge φ_edge where n* leaves [0, 3], and the monotonicity of
    M_t(φ).
  - Δ_th(M_t) is the largest shift at the best point of each cutoff choice, over test A's full set V1–V7 (V1, V2a/b,
    V3, V4, V5a/b, V6a/b, V7).
- **H-N, the seesaw scale.** m_ν3^min at each point, as in test A.

### 0.6 Labels

Applied in this order:
1. If no grid point, for either cutoff, has n* ∈ [0, 3]: **H-T FAIL**.
2. Else, if Δ_th > 5 GeV at the best point: **H-T INCONCLUSIVE**.
3. Else **H-T PASS** if some point, including a refined crossing, has |M_t^pred − 172.57| ≤ 2 × 0.29 + Δ_th of its
   cutoff choice. **H-T FAIL** otherwise.

- **H-N:** PASS if m_ν3^min ≤ 0.20 eV at the H-T-best point. FAIL if it exceeds 0.20 eV there and in every variant
  V1–V7.
- **Overall:** ALIVE if H-T and H-N pass; DEAD if either fails; INCONCLUSIVE otherwise.

### 0.7 Stated priors

| item | prior |
|---|---|
| K0–K3 pass | 90 % |
| H-T FAIL | 90 % |
| M_t decreasing in φ where n* exists (primary) | 80 % |
| overall DEAD | 90 % |

### 0.8 What each outcome means (stated in advance)

- **DEAD.**
  - The finite-Higgs fallback inherits test A's failure, and makes it worse. The spectral Higgs relations are
    incompatible with the observed top mass, whatever the Kaluza–Klein share of the gauge kinetic terms.
  - Together with the hybrid test, the Higgs sector can then come neither from the geometry of N nor from the finite
    spectral action in its minimal form.
- **ALIVE.** This would be an accommodation, not a prediction: n and S are both fitted to (M_h, M_t). The remaining
  outputs would be m_ν and a/b (and whether a/b < √(5/3)).

(Results follow below; nothing above this line was edited after the run.)

## Results (27 September 2026)

**Overall label under the frozen rules: DEAD (H-T FAIL, H-N PASS).**
- Run 1 also gave DEAD, but for a wrong reason. A script bug discarded every root; see the deviation below.
- Run 2 fixes the bug. The best point over both cutoff choices and the whole spectral share gives M_t = 186.20 GeV. That
  misses 172.57 GeV by 13.6 GeV against an allowance of 1.09 GeV.
- The Kaluza–Klein share of the gauge kinetic terms makes test A's failure worse, not better. M_t falls as the spectral
  share grows, and even the fully spectral SU(2) end (K_L = 0) is 4.5 GeV worse than test A.

### Files, hashes, runs

- **Protocol prefix** `ad42b096…1185`, checked at start-up in both runs (PASS). The engine hash matches (PASS).
- **Script** `scripts/hfh_run.py`: run 1 `302ee248…9b9f`, run 2 `cbe3ba2b…0997`.
- **Logs** `results/hfh_run_run1_output.txt` (166 s) and `results/hfh_run_run2_output.txt` (276 s).
- **Records** `results/hfh_run_run1.json` and `results/hfh_run.json`.
- **Deviation (the only one).**
  - In run 1, the K2 tie check re-ran each solution's trajectory without dense output, then called `ps_state` on it.
    That raised "NoneType object is not callable" at every grid point that had a root (φ ≥ 0.5). The whole point was
    discarded, so the labels saw "no n* anywhere" and returned H-T FAIL / DEAD.
  - Run 2 passes `dense=True` to that one call. Nothing else changed.
  - Run 1's scans are identical to run 2's: the same M_h and M_t at every n. They already show n* at φ = 0.5
    (M_t ≈ 198 GeV).

### Controls (PASS)

- **K0.** The engine's test-A path gives n* = 1.978537, M_t = 181.7402 GeV and M_h = 125.2000 GeV, with
  Λ = 1.2224 × 10¹⁵ GeV, m_R = 3.8212 × 10¹³ GeV and g = 0.531318.
- **K1.** With the tie released, Λ = Λ_A and g_S = g_A, the new start code fits g₄ = g_L = 0.531318386600 (= g_A). m_R
  agrees to 2.8 × 10⁻¹⁴, and M_t and M_h agree with test A's to 2.6 × 10⁻¹³ GeV.
- **K2.** The tie residual is at most 1.4 × 10⁻¹⁵, and g_S ≥ max g_i at every solution.
- **K3.** K_L = 8.9 × 10⁻¹⁶ at φ = 1 (primary).

### H-T: the top–Higgs relation

- **The S ranges.** S_min = 2/π = 0.6366.
  - Primary: S_max = 3.7995, reached where K_L = 0, at Λ = 1.215 × 10¹⁸ GeV.
  - Variant: the cap at Λ = M̄_Pl gives S_max^b = 3.5755.

| cutoff | φ | g_S | Λ (GeV) | n* | M_t (GeV) | a/b | m_ν3^min (eV) |
|---|---|---|---|---|---|---|---|
| 1/a | 0.02, 0.15, 0.30 | 1.195, 0.949, 0.794 | 5.2–6.0 × 10¹⁷ | — (M_h ≥ 149 GeV for all n ∈ [0, 3]) | — | — | — |
| 1/a | 0.50 | 0.6715 | 6.74 × 10¹⁷ | 2.8032 | 198.19 | 1.445 | 0.159 |
| 1/a | 0.70 | 0.5923 | 7.95 × 10¹⁷ | 2.5183 | 192.75 | 1.584 | 0.140 |
| 1/a | 0.85 | 0.5484 | 9.44 × 10¹⁷ | 2.3412 | 189.25 | 1.892 | 0.129 |
| 1/a | 0.98 | 0.5174 | 1.166 × 10¹⁸ | 2.2066 | 186.58 | 4.20 | 0.121 |
| 1/a | 1.00 (K_L = 0, b → 0) | 0.5130 | 1.215 × 10¹⁸ | 2.1874 | **186.20** | ∞ | 0.120 |
| 1/b | 0.02–0.30 | — | — | none | — | — | — |
| 1/b | 0.50 | 0.6891 | 9.38 × 10¹⁷ | 2.8886 | 199.29 | 1.440 | 0.167 |
| 1/b | 0.70 | 0.6093 | 1.159 × 10¹⁸ | 2.6086 | 194.16 | 1.550 | 0.149 |
| 1/b | 0.85 | 0.5648 | 1.485 × 10¹⁸ | 2.4377 | 190.86 | 1.743 | 0.138 |
| 1/b | 0.98 | 0.5333 | 2.20 × 10¹⁸ | 2.3143 | 188.41 | 2.253 | 0.133 |
| 1/b | 1.00 (Λ = M̄_Pl) | 0.5288 | 2.435 × 10¹⁸ | 2.2982 | 188.08 | 2.433 | 0.132 |

- **Where n* exists.** Only for φ ≥ 0.5 (φ_edge lies between 0.3 and 0.5 in both cutoff choices). Below that, M_h stays
  above 149 GeV for every n ∈ [0, 3].
- **The trend.** M_t decreases monotonically in φ for both choices. There is no sign change of M_t − 172.57, so no
  refinement was needed. Every point is perturbative and bounded, and m_R ≈ 2.6–2.8 × 10¹³ GeV throughout.
- **Δ_th at the best points (full V1–V7).**
  - Largest shifts: V5 ±0.51 GeV, V3 +0.22/+0.30 GeV, V4 +0.14 GeV, V6 ±0.08 GeV. V1, V2 and V7 are ≤ 0.03 GeV.
  - So Δ_th = 0.514 GeV (1/a) and 0.516 GeV (1/b), and the bound is 1.09 GeV.
  - The misses are 13.6 GeV (1/a) and 15.5 GeV (1/b). **H-T FAIL.**
- **Recorded: the radius ratio.** a/b ≥ 1.44 wherever n* exists, and it grows toward φ = 1. The spectral share never
  brings the geometry to the doublet–triplet side (a/b < √(5/3)). The best points are the degenerate b → 0 or Λ = M̄_Pl
  limits.
- **Pole inversion (rule 5).** These M_t values lie 13–27 GeV from the inversion's pivot. They are exact in sign and
  size class, not in their last GeV.

### H-N: the seesaw scale (PASS, with a caveat)

- m_ν3^min = 0.120 eV at the best point (≤ 0.20 eV). The variants range from 0.038 (V2a) to 0.375 eV (V2b), because the
  matching scale rescales M_N.
- **Caveat.** As in test A, m_ν3^min is a lower bound on the heaviest neutrino. With the oscillation splittings, m₃ = 0.12 eV
  gives m₁ ≈ m₂ ≈ 0.109 eV and Σm_ν ≈ 0.34 eV, which Planck and DESI exclude. The frozen H-N window is generous. Its PASS does not rescue
  anything: the overall label is set by H-T.

### What it means

1. **The finite-Higgs fallback is excluded, and more firmly than test A.**
   - Adding the Kaluza–Klein gauge kinetic terms to the spectral model moves the cutoff up to 5 × 10¹⁷ – 2 × 10¹⁸ GeV.
     The longer Pati–Salam running raises the top Yukawa.
   - The best case is the limit where the spectral action supplies the whole SU(2) kinetic term. It still gives
     M_t = 186.2 GeV, against test A's 181.7 GeV and the observed 172.57 GeV.
   - A larger Kaluza–Klein share makes it worse still: below φ ≈ 0.4 no value of n even reproduces M_h.
2. **The spectral Higgs relations fail on a third, independent footing.**
   - Test A had unified couplings at 10¹⁵ GeV. Test C.1 had quartics vanishing at the Planck scale. This test has
     Kaluza–Klein gauge terms at the compactification scale.
   - In all three, the culprit is the same: the spectral sum rule 3y_t² + y_ν² = 4g_S² ties y_t at the cutoff to a gauge
     coupling of order 0.5, which is too large for the observed top mass.
3. **The Higgs sector cannot come from either source in its minimal form.** Together with the hybrid test:
   - the geometry of N cannot supply a light Majorana Higgs;
   - the finite spectral action with its standard relations cannot reproduce the top mass, with or without the
     Kaluza–Klein gauge terms.

   What remains is either a Higgs sector taken as input, or a new mechanism. That is the subject of the Majorana-triplet
   brainstorm that follows.
4. **By-product.** The finite-Higgs route never produces a/b below √(5/3). If this route were used, geometric
   doublet–triplet splitting would be unavailable even in principle.

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| K0–K3 pass | 90 % | **PASS** |
| H-T FAIL | 90 % | **FAIL** (best 186.20 GeV; miss 13.6 GeV against 1.09 GeV) |
| M_t decreasing in φ where n* exists (primary) | 80 % | **yes** (and in the variant) |
| overall DEAD | 90 % | **DEAD** |

## Erratum (30 October 2026, spectral-action audit; not part of the frozen protocol or of the run)

Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 (finding P-1), confirmed by a verifier.
No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.

- **The top-mass read-out (P-1).** The best M_t of l.136–137 and of the outcome table (l.235) comes from
  `scripts/pt_engine.py`, which reads the couplings at the fixed scale 172.57 GeV; the NNLO pole-mass fit it
  inverts is defined at μ = M_t. Read at μ = M_t, the best point gives M_t ≈ 185.6 GeV, not 186.20: 185.51 GeV at
  the run's n*, and about 185.62 GeV with n* refitted to M_h.
  - The refit is a linear estimate from the run's own n-scan; the same estimate reproduces Test A's and C1's exact
    refits to 0.004 GeV (`notes/spectral_action_audit_2026-10-30/working/V1/V1_report.txt`, item 1).
  - The miss is about 13.0 GeV against 1.09 GeV, not 13.6. H-T FAIL and DEAD stand.
  - The restatement, its submission copy and the record split printed 186.2 GeV; all were corrected on 30 Oct.
    Reading A keeps 186.20 (appA_numerics.tex l.912–913, sec8_status.tex l.208); its erratum is §7.1 of the audit
    note.
