# Test SR0: the charged-lepton masses from the benchmark's own Yukawa form, with no free parameter -- frozen protocol (29 November 2026)

*Written at the author's request of 29 Nov ("do route 1 then 2"; route 1 = fix the VEV ratios of the flavour sum
rule from the benchmark's own light doublet). Main session. Short protocol: frozen before any evaluation of the sum
rule at the benchmark's (x, y). Not refereed before the freeze (stated as a deviation from the record's usual
practice; the result will be refereed). Results are appended below the marker.*

## 1. Premises (none new)

- **P:** the construction's generalised parity; Dirac family matrices Hermitian
  (`notes/theta_bar_scoping_2026-11-11/SCOPING_REPORT.txt` §2.1).
- **The benchmark's Yukawa form:** only Φ (1,2,2) and Σ (15,2,2) couple, with family matrices Y and S; no Φ̃ or Σ̃
  coupling. This is the form of the benchmark's own third-family fit (`notes/gl_joint_nt4_2026-11-11/gljn4/
  gljn4_eng.py`, `resid3`: M_u = v cβ (y u₀ + k_q s u₁); no Φ̃, Σ̃ terms), extended to three families with Hermitian
  3×3 Y and S.
- **The benchmark's light doublet:** one light doublet, family-universal, real; stored as (tanβ, u, d) with
  u = (Φ_u, Σ_u), d = (Φ_d, Σ_d) normalised.

## 2. The prediction

With k_q = 1/√12, cβ, sβ from tanβ:

    M_u = v cβ (u₀ Y + k_q u₁ S),   M_d = v sβ (d₀ Y + k_q d₁ S),   M_e = v sβ (d₀ Y − 3 k_q d₁ S).

Eliminating Y and S (a₀ = cβu₀, a₁ = cβu₁, b₀ = sβd₀, b₁ = sβd₁, Δ = a₀b₁ − a₁b₀):

    M_e = x M_u + y M_d,   x = 4 b₀ b₁ / Δ,   y = −(a₁ b₀ + 3 a₀ b₁) / Δ.

**No continuous parameter.** x and y are read from the stored light state.
- **Primary:** H_b, `notes/strip_predictions_sp_2026-11-28/working/out/rec_Hb.json`, path `s2/final/lowE`
  (tanβ = 0.563244, u = (0.9999998, 0.0006142), d = (0.0278017, −0.9996135)).
- **Reported:** K1 (`notes/gl_joint_nt2_2026-11-11/gljn2/out/S2_c1_it1.json`, `final/yuk`) and the 11 other strip
  points of Test SP (`rec_*.json`, `s2/final/lowE`).
- **What is used up.** The benchmark's third-family fit solves (y, s, PQ amplitude) from m_t, m_b, m_τ, so the
  τ relation is built in (approximately: the fit is one-family). **m_μ and m_e are the predictions.** The statistic
  below still includes m_τ; the reading counts 2 genuine predictions.

## 3. Data, basis and signs

- Data at μ_m = m_R = 4.51799 × 10¹³ GeV from Test Y's `ty_common.data_at` (two-loop SM running; Test Y's floors:
  masses ≥ 2 %): 6 quark masses, 4 CKM parameters, 3 charged-lepton masses.
- Hermitian M_u, M_d have equal left and right rotations. In the down-diagonal basis M_d = diag(σ_d m_d, σ_s m_s,
  m_b), M_u = V† diag(σ_u m_u, σ_c m_c, m_t) V with V the standard CKM matrix. The eigenvalues of M_e do not depend on
  the five unphysical phases (they conjugate M_e by a diagonal phase matrix).
- **Signs:** t and b positive (the benchmark's third-family convention, which fixes the sign of x); σ_u, σ_c, σ_d,
  σ_s ∈ {±1}: **16 sign patterns**, each evaluated; the reported statistic is the minimum over them.

## 4. Statistic and labels

- χ² = Σ (nuisance pulls)² over the 10 quark-sector inputs (Gaussian, Test Y's σ) + Σ (lepton pulls)² over
  m_e, m_μ, m_τ (Test Y's σ: max(relative error, 2 %)), minimised over the nuisance parameters (least squares, 40
  starts per pattern: central values and perturbations of 0.5σ–2σ), then over the 16 patterns.
- 3 lepton constraints, 0 parameters: nominal 3 degrees of freedom (2 genuine, §2).
- **PASS:** χ²_min ≤ 7.81 (95 %, 3 dof). **MARGINAL:** 7.81 < χ²_min ≤ 16.27. **FAIL:** χ²_min > 16.27 (99.9 %).
- Reported with the label: the local p-value and the look-elsewhere-corrected p over 16 patterns,
  p_global = 1 − (1 − p_local)^16; the best pattern; the pulls; χ² without m_τ (2 dof).

## 5. Power controls (reported; qualifier)

The same statistic on data with one lepton mass made wrong: m_μ × 0.5, × 1.5, × 2; m_e × 0.5, × 2 (σ scaled with
the value). **If the primary PASSes and 3 or more of the 5 controls also PASS, the label carries [LOW-POWER].**

## 6. Priors (before running)

FAIL 0.55 (the electron: with y = −3 and nearly diagonal structure, m_e ≈ 3 m_d at m_R is a factor ≈ 7 too large
unless the M_u off-diagonal terms cancel it); MARGINAL 0.15; PASS 0.30.

## 7. Disclosure

Scoping Y-P0 (`notes/yp0_parity_flavour_scoping_2026-11-29/`) fitted the same sum rule with x and y **free** (best
fits at (x, y) ≈ (−0.125, 10.3), (0.140, −8.69), (0.087, −7.80); χ² < 1.3) and found no power. The value of the rule
at the benchmark's (x, y) ≈ (0.0626, −3.00) has not been evaluated. The values of x across the stored points were
computed from the light states before this freeze (x ≈ 0.0626 at all 13 points); that uses no lepton data beyond what
the benchmark's own fit used.

## 8. Implementation

`scripts/sr0_run.py` (refuses to run unless the sha256 of this file up to and including the marker equals its
EXPECTED_SHA). Outputs `results/sr0_run1_output.txt` and `.json`. Python and packages as Test Y.

(Results follow below; nothing above this line was edited after the run.)


## Freeze record (appended 29 November 2026, at freezing)

- frozen_prefix_sha256 = `da3fce34e044f8c7060f949b1a965a2b94b01517faa9df69763fe08a791a6d82`
- `scripts/sr0_run.py` sha256 = `a0763ccd51862a55b531307d4018a94621d0bbb858882ad85f7673042ff85ad6`; `scripts/ty_common.py` unchanged (Test Y).
- No evaluation of the sum rule at the benchmark's (x, y) before this record.

## Results (run 1, 29 November 2026)

`results/sr0_run1_output.txt`, `results/sr0_run1.json`. Prefix check PASS (da3fce34…).

### Verdict under the frozen rules: FAIL

- **(x, y) at the stored light states:** x = 0.062635–0.062636, y = −2.99993 ± 1e-5 at all 13 points (H_b, K1 and the
  11 strip points). The benchmark's third-family fit pins x ≈ (m_τ + 3 m_b)/m_t, so the prediction does not depend on
  the point.
- **Primary (H_b): χ²_min = 51.45** over 16 sign patterns (next best 55.1; the rest 122–810); p_local = 3.9e-11,
  p_global(16) = 6.3e-10. Best pattern σ_u = σ_c = −1, σ_d = −1, σ_s = +1.
- **Where it fails.** At the best point the lepton masses are reproduced (pulls e +0.27, μ +0.54, τ −0.19; predicted
  m_e, m_μ, m_τ = 0.478 MeV, 101.2 MeV, 1.694 GeV) only by pulling **m_d(m_R) by −6.94σ** (to about half its
  value); every other nuisance pull is ≤ 1.4σ (s₁₂ +1.37, δ_CKM +0.75, m_s −0.51). χ² without the τ term: 51.42.
  Every other stored point gives the same (χ² 51.45).
- **Power controls (H_b):** m_μ × 1.5 FAIL (χ² 88.0), m_μ × 2 FAIL (214.8), m_e × 0.5 FAIL (65.9), m_e × 2 FAIL
  (27.9), m_μ × 0.5 MARGINAL (7.83). **0 of 5 pass: the test has power.**

### Reading

- **The benchmark's Yukawa form does not extend to three families.** With only Φ and Σ coupling, Hermitian family
  matrices and the benchmark's light doublet, M_e = 0.0626 M_u − 3 M_d has no free parameter. It reproduces m_τ (built
  in by the benchmark's third-family fit) and **m_μ (a genuine zero-parameter success: m_μ × 1.5 is rejected at
  χ² 88)**, but the electron needs m_d(m_R) about half its measured value: the first-family Georgi–Jarlskog problem.
- **Consequence for the benchmark (R5: no count change).** A three-family completion of the benchmark needs Yukawa
  couplings beyond its third-family form: Φ̃ or Σ̃ couplings (i.e. Peccei–Quinn-violating Yukawas), another
  representation, or corrections of order m_d at m_R. Each adds parameters.
- **Caveats.** Tree-level matching at m_R with Test Y's running (no threshold corrections); m_d's uncertainty at m_R
  as Test Y's data vector (about 7 %); the one-family third-family fit taken as fixing (x, y). A factor-2 shift in
  m_d(m_R) from threshold effects is not expected, but it is not computed here.
- Priors: FAIL 0.55; outcome FAIL.

### Results referee (29 Nov) and dispositions

`notes/test_sr0_2026-11-29/referee_results.txt`: **SOUND WITH CORRECTIONS. The FAIL stands.** Integrity checks pass;
the algebra (x, y), the reading of the engine (light state = lowest eigenvector in (Φ_u, Σ_u, Φ_d, Σ_d); only Φ and Σ
couple in `resid3`), the basis and sign treatment (t-negative patterns give m_τ ≈ 8 GeV, χ² ≥ 2886, so the 16
patterns are exhaustive) are confirmed; χ²_min = 51.4515 reproduced independently, and a ±8σ global scan over all 16
patterns returns the same per-pattern list with nothing lower. All items accepted
(`notes/test_sr0_2026-11-29/DISPOSITIONS_results.txt`):
- **M1 — correction to the Reading.** "m_μ (a genuine zero-parameter success: m_μ × 1.5 is rejected at χ² 88)" is
  **withdrawn**. The 88 contains the 51.45 baseline (the increase is 36.6), and the m_μ × 0.5 control reaches 7.83.
  The correct statement: **with m_d(m_R) at its measured value the rule fits m_μ or m_e, but not both** — without
  m_e, χ² 0.41 but m_e comes out 2.34 MeV (×4.9); without m_μ, χ² 0.48 but m_μ comes out 31 MeV (×0.31). Both fit
  only with m_d(m_R) ≈ 0.51 × its value (0.583 vs 1.153 MeV); at the best point m_e/m_d = 0.82 against the data's 0.41.
  At central quark values the best pattern gives m_e = 2.25 MeV (×4.7) and m_μ = 104 MeV.
- **S1.** The failure is a joint tension of the (e, μ) pair against (m_d, m_s), roughly m_e m_μ against 9 m_d m_s;
  placing the pull on m_d is the optimiser's choice, not a unique attribution.
- **S2.** The power on m_μ is lopsided: m_μ × 0.5 misses the PASS cut by 0.02.
- **S3 (scope).** "Does not extend to three families" holds under the premises: Hermitian family matrices, one real
  family-universal light doublet, tree-level matching at m_R. Further escapes besides Φ̃/Σ̃ couplings: family-
  dependent effective VEV ratios (e.g. mixing with heavy doublets), or order-one first-family threshold effects.
- Minor: Test Y's m_t(m_R) = 79.03 GeV vs the benchmark's top Yukawa ↔ 79.82 GeV (1 %, absorbed by the m_t nuisance);
  the prior's "factor ≈ 7" vs the actual ×4.7 at central values (priors frozen); the needed m_d shift (49 %) is far
  beyond its 7.1 % uncertainty.
