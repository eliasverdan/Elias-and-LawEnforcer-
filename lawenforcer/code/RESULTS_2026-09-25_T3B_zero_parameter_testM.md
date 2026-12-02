# Test T3, stage B: Test M's model at the values of n fixed by principles — frozen protocol (25 September 2026)

*Written for `FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md` (T3) after stage A's results were appended to
`RESULTS_2026-09-25_T3A_principles_for_n.md`, and frozen before any engine run at those values. Everything above the
marker line at the end of this protocol is frozen. Results are appended below it.*

## 0. Purpose and rules

- **The question.** Can a principle fix n before the output is seen, so that (M_t, M_h) become two predictions of Test
  M's model? Stage A evaluated the candidates without computing M_t or M_h. This stage runs Test M's model at the
  values (or conditions) stage A wrote down, with no refit.
- **Rules.**
  - The frozen prefix is hashed as for T1–T4.
  - Scripts `scripts/dt3b_*.py` check this prefix; logs are `results/dt3b_*_runN_output.txt` and records
    `results/dt3b_*.json`.
  - Imported unchanged: `pt_engine.py`, `pl_common.py` (with its `upper_start` rebinding), `jl_common.py` (with
    `swap_content`) and `mp_common.py`.
  - New code: a solver for conditions at k_tr, built on `pl_common.run_point` exactly as `pl_common.solve_Q` is,
    including its M_t self-consistency iteration.
    - Before freezing, it was checked at Test M's own k_tr values only. It returns Test M's central solution, to
      10⁻⁹ in the unknowns, from a perturbed start.
    - No principle's value was run before freezing.
  - A variant not listed here cannot change a label.

## 1. The values carried over from stage A (copied, not recomputed)

| candidate | stage-A label | what is imposed here |
|---|---|---|
| (i-a) AS fixed point, all three Yukawas interacting | FIXES | n_k ≡ y_ν²/y_t² = 15/22 = 0.681818 and f²/y_t² = 21/22 = 0.954545 at k_tr (uncertainty ± 0.05 on n_k); the neutrino mass is an output |
| (i-b) AS fixed point for y_t, y_ν; f from the neutrino target | FIXES by condition | n_k = 1 − f²/(3y_t²) at k_tr and m_ν3 = 0.050 eV |
| (ii) finite-geometry condition on the Dirac block | SILENT | nothing: no stage-B run (the equalizer jumps only at the degenerate r = 0, which lies outside the A_SM Hodge-allowed set) |
| (iii) y_τ/y_b at m_R under a common admixture | FIXES | n(m_R) = 2.3562 ± 0.3387 (Test M's own condition, with n fixed instead of fitted) |

## 2. The model and the runs

- **The model is Test M's central model, unchanged:**
  - content LRT and parity;
  - the multiple-point condition at k_tr = M̄_Pl (all tracked quartics zero, β_λh(k_tr) = 0);
  - the gauge fit and M_t self-consistency;
  - the neutrino estimate and the tree matching at m_R.
- **B-ia.** The six unknowns are solved from: the three gauge conditions, β_λh(k_tr) = 0, n_k = 15/22 and
  f_k²/y_t,k² = 21/22.
  - Predictions: M_t, M_h and m_ν3.
  - The solver starts from Test M's central solution and moves the two targets from Test M's values to the
    principle's in 8 equal steps (continuation), solving at each step.
- **B-ib.** The same, with the conditions n_k + f_k²/(3y_t,k²) = 1 and m_ν3 = 0.050 eV.
  - Continuation from Test M's central solution: the target of n_k + f_k²/(3y_t,k²) goes from Test M's value to 1.
- **B-iii.** Test M's own conditions (`mp_common.q_at`) at n(m_R) = n_bτ, with no fit. n is walked from n* to n_bτ in
  6 steps, so that the solver stays on its branch.
- **Variants.** Each variant is solved from the central solution's unknowns (B-ia, B-ib), or by the same walk in n
  (B-iii). A variant that finds no solution counts as unsolved.

## 3. Variation set (defines Δ_th, per candidate)

Each variant re-solves the candidate's conditions at the same principle. Nothing is refitted to M_h.
- W1a, W1b, W2, W3a, W3b, W4, W5, W6a, W6b, W7a, W7b, W8, W10 and W11, as in Test M. W8 does not apply to B-ia, which
  has no neutrino target.
- W13a, W13b: the principle's own band. For B-ia, n_k = 15/22 ± 0.05; for B-iii, n = n_bτ ± δn_bτ. There is none for
  B-ib.
- Δ_th(X) = max |X_variant − X_central| over the consistent variants (Test M's (a)–(d)), for X = M_t and M_h.

## 4. Decision rules (per candidate)

- **PASS** iff the central solution exists and is consistent, at most 3 variants are inconsistent or unsolved,
  Δ_th(M_t) ≤ 5 GeV and Δ_th(M_h) ≤ 5 GeV, and both
  |M_t − 172.57| ≤ 2 × 0.29 + Δ_th(M_t) and |M_h − 125.20| ≤ 2 × 0.11 + Δ_th(M_h).
- **FAIL** iff the central solution exists and is consistent, the cap and the 5 GeV limits hold, and either deviation
  exceeds its bound.
- **INCONCLUSIVE** otherwise, including when the solver reaches no central solution. The result then records where
  the continuation stopped.
- A PASS would be the programme's first zero-parameter prediction. This is said only if it happens.

## 5. Stated priors (before any stage-B computation)

The drafting estimates are:
- in Test M's S1 scan, M_h falls by about 33 GeV per unit of n near n = 1.5 and M_t by about 14 GeV;
- n ≈ 0.64 at m_R (what n_k = 15/22 runs to) would give M_h ≈ 150 GeV;
- n ≈ 2.36 would give M_h ≈ 100 GeV.

| candidate | PASS | FAIL | INCONCLUSIVE |
|---|---|---|---|
| B-ia | 3 % | 85 % | 12 % |
| B-ib | 3 % | 80 % | 17 % (the continuation may not reach the condition) |
| B-iii | 3 % | 90 % | 7 % |

(Results follow below; nothing above this line was edited after the run.)


## Results (appended 25 September 2026, after the runs)

### Files, hashes and deviations

- **Script:** `scripts/dt3b_run.py` (with `scripts/dt_common.py`). **Logs:** `results/dt3b_run_{ia,ib,iii}_run1_output.txt`,
  one process per candidate. **Records:** `results/dt3b_run_{ia,ib,iii}.json`.
- **Hashes.** Each run checks the frozen prefix (`0529cfbb…2dbf`) and the four engines (all PASS). n_bτ = 2.3562 ± 0.3387
  is read from the frozen prefix.
- **No deviations.**

### Verdicts under the frozen rules

| candidate | label | central M_t, M_h (GeV) | what decides the label |
|---|---|---|---|
| **B-ia** (n_k = 15/22, f²/y_t² = 21/22 at k_tr) | **INCONCLUSIVE** (central inconsistent) | 183.96, 153.32 (m_ν3 = 0.056 eV) | Test M's (d) fails: λ_s(m_R) = −0.0202. Every variant is inconsistent the same way |
| **B-ib** (n_k + f²/(3y_t²) = 1, m_ν3 = 0.050 eV) | **INCONCLUSIVE** (central inconsistent) | 184.28, 154.14 (n_k = 0.6407, f²/y_t² = 1.078) | (d) fails: λ_s(m_R) = −0.0154. Only W3b (m_R/3) is consistent |
| **B-iii** (n(m_R) = n_bτ = 2.3562) | **INCONCLUSIVE** (Δ_th(M_h) = 9.97 GeV > 5 GeV) | 162.84, 100.39 (consistent) | Δ_th(M_t) = 4.44 and Δ_th(M_h) = 9.97, both set by the principle's own band W13 (n = 2.02 and 2.69). 3 variants are unsolved or inconsistent (W3a, W3b, W4), so the cap holds |

**No candidate passes.** There is no zero-parameter prediction.

### B-ia and B-ib: the asymptotic-safety ratios leave the model without a ν_R vacuum

- **B-ia is an RG-invariant ray.** n(m_R) = n_k = 15/22 exactly, in every variant but W13.
  - With F = 3(T − N) and 4F + N = (9/2)T, the one-loop β functions of y_t, y_ν and f coincide. So the three ratios
    are invariant under the running, and the fixed-point condition at k_tr fixes n at every scale.
  - The drafting estimate (n ≈ 0.64 at m_R) was B-ib's value, not B-ia's.
- **The singlet quartic comes out negative.** At the principle's values the Majorana Yukawa is about half of Test M's
  at k_tr: f = 0.41 (B-ia) and 0.44 (B-ib), against 0.865.
  - The Majorana box that makes λ_s positive in Test M is then too weak. λ_s runs from zero at k_tr to −0.020 and
    −0.015 at m_R.
  - The heavy-singlet removal is then invalid: the ν_R vacuum does not exist in the model's tree matching. Test M's
    (d) fails.
- **The Higgs mass shows it too.** λ_hs(m_R) = 0.003–0.004, against Test M's 0.059, so the singlet threshold that lowers
  M_h in Test M is absent. M_h = 153–154 GeV is essentially λ_h(m_R) with no threshold.
- **The misses, recorded.** Even ignoring the inconsistency, M_t would miss by 11.4–11.7 GeV and M_h by 28–29 GeV.
- **Reading.** The AS fixed-point ratios are incompatible with the Planck-critical vacuum of Test M's model: f² ≈ y_t²
  cannot hold with λ_s = 0 at k_tr and a stable ν_R vacuum at m_R.

### B-iii: y_τ/y_b under a common admixture

| variant | M_t | M_h | consistent |
|---|---|---|---|
| central | 162.84 | 100.39 | yes (λ_s(m_R) = +0.190) |
| W1a, W1b | 160.69, 164.53 | 98.65, 101.04 | yes |
| W2, W5 | 162.70, 162.98 | 100.18, 100.45 | yes |
| W3a, W3b | — | — | no solution (the n-walk stops at its first step, n = 1.69, as Test M's W3 variants do) |
| W4 | 163.44 | 102.56 | no: Test M's (c), as in Test M |
| W6a, W6b | 162.28, 163.39 | 100.00, 100.77 | yes |
| W7a, W7b | 162.76, 162.92 | 100.25, 100.52 | yes |
| W8 | 163.27 | 100.14 | yes |
| W10, W11 | 162.37, 163.01 | 99.65, 100.67 | yes |
| W13a (n = 2.0175) | 167.27 | 110.36 | yes |
| W13b (n = 2.6949) | 158.64 | 91.36 | yes |

- **The deviations exceed even the inflated bounds.** They are 9.73 GeV (M_t) and 24.81 GeV (M_h), against bounds of
  5.02 and 10.19 GeV. So the label is INCONCLUSIVE only because Δ_th(M_h) = 9.97 > 5 GeV.
- **Where that Δ_th comes from.** It is the principle's own band. δn_bτ = 0.339 is set by the one-loop QCD variant of
  stage A, whose m_b(M_Z) = 3.08 GeV is itself 0.22 GeV off.
- **Recorded, cannot change the label.** Without W13, Δ_th = 2.15 (M_t) and 1.74 (M_h), and the deviations exceed their
  bounds (2.73 and 1.96) by a factor of 3.6 and 12.7.
- **Reading.** Under a common 126 admixture, b–τ requires n ≈ 2.4. That puts M_h near 100 GeV: y_τ/y_b and the Higgs
  mass cannot share one admixture in this model.

### Stated priors against outcomes

| candidate | PASS / FAIL / INCONCLUSIVE | outcome |
|---|---|---|
| B-ia | 3 / 85 / 12 % | INCONCLUSIVE (central inconsistent) |
| B-ib | 3 / 80 / 17 % | INCONCLUSIVE (central inconsistent) |
| B-iii | 3 / 90 / 7 % | INCONCLUSIVE (Δ_th(M_h) > 5 GeV; misses exceed even the inflated bounds) |

- The drafting estimates held: M_h ≈ 150 GeV at n ≈ 0.64 (153–154) and ≈ 100 GeV at n ≈ 2.36 (100.4).
- The INCONCLUSIVE outcomes come from the rules' consistency and 5 GeV guards, not from closeness to the data.
