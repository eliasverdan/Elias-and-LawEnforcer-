# The Lorentzian lock, rerun with an analytic derivative check — frozen protocol (26 September 2026)

*Written at the author's request ("rerun the Lorentzian lock with an analytic derivative check") before any
computation for this protocol. Everything above the marker line at the end is frozen. Results are appended below it.
Deviations are recorded there, and the verdict under the frozen rules is always reported first.*

## 0. Purpose, rules and inputs

### 0.1 Why a rerun

- **Job 2's formal label.** Job 2 of `RESULTS_2026-09-26_lorentzian_spectral_action.md` (prefix `2dd5b8b0…713c`)
  tested the gauge-kinetic lock for the Feynman spectral action of the one-sided (Dang–Wrochna) cutoff class. It was
  **INCONCLUSIVE** under its frozen rules for one reason only:
  - its check N1 required F_B″ = f to 10⁻⁶, with F_B″ computed as a Richardson finite difference (step 0.02) of the
    quadrature values of F_B;
  - the largest error was 1.1 × 10⁻⁴, so N1 failed.
- **Every other check passed.**
  - the Fresnel factor, to 9 × 10⁻¹¹;
  - the two routes to F, to 6.0 × 10⁻⁹;
  - the lock identity, to 1.8 × 10⁻¹⁴;
  - the scan: 0 counterexamples in 90 000 rank-one-preferred cases.
- **The recorded diagnostic** (`scripts/lsa_job2_diag_n1.py`) showed two things:
  - the finite-difference error grows as the step shrinks, the signature of quadrature noise amplified by 1/h²;
  - the analytic proper-time second derivative ∫φ(t)e^{−itx}dt equals an independently computed f to 1.9 × 10⁻⁸ on
    Job 2's N1 members.

  The frozen tolerance was therefore unreachable by the method. That diagnostic cannot change Job 2's label.
- **This protocol reruns Job 2 as a new pre-registered test.** Three things change:
  - the finite-difference check is replaced by the analytic one;
  - every verdict-bearing sample is drawn from a **fresh seed**, so the rerun is an independent replication, not a
    replay of known numbers;
  - reproduction controls tie the new code to Job 2's recorded numbers.

### 0.2 Rules

1. **Freezing.** Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker
   line). The script `scripts/llr_rerun.py` checks this hash at start-up through `scripts/llr_common.py`.
2. **Files.** Logs `results/llr_rerun_runN_output.txt`, one per run, failed runs kept. Record `results/llr_rerun.json`.
3. **Code.** The functions of `scripts/lsa_job2_lorentzian_lock.py` are copied unchanged into `scripts/llr_rerun.py`:
   the members, φ, f, the S-family spline, K, ΔV, the form-factor minimum, the spreads, the Fresnel factor, F_A, F_B,
   the scan, the Abel weight and NNLS. The copy is needed because that script executes on import. The one new
   function is the analytic derivative of §1.2. Controls C1–C3 verify the copy against Job 2's records.
4. **Variants.** A variant outside §3 may be reported, but it cannot change a verdict.
5. **Reporting.** Every verdict states the numbers it rests on.
6. **Runtime.** CPython 3.12 (`…\codex-primary-runtime\dependencies\python\python.exe`) with `scripts/_deps`, and
   `PYTHONIOENCODING=utf-8`.
7. **Crash protection.** Each part runs in its own guarded block. A crash is logged and makes the verdict
   INCONCLUSIVE.

### 0.3 Conventions (Job 2's, unchanged)

- **The cutoff class.** f(x) = ∫₀^∞ φ(t)e^{−itx}dt.
  - Family R: φ = Σ_k w_k t^{n_k} e^{−a_k t}, with n_k ∈ {2, 3, 4}, Re a_k ∈ [0.3, 3], Im a_k ∈ [−2, 2], complex w_k,
    and one to three terms.
  - Family S: an extra factor e^{−b_k/t}, with b_k ∈ [0.01, 0.3] in the scan and b_k ∈ [0.2, 0.3] in N1.
- **The two routes to F** (Lemma W's Euclidean side).
  - F_A(x) = ∫_x^∞ (v − x) f(v) dv.
  - F_B(x) = −∫₀^∞ φ(t) t^{−2} e^{−itx} dt.
- **The lock comparison.** For each real-part rule θ, the real cutoff g_θ = Re(i e^{iθ} f), the difference
  ΔV = ∫₀^M g_θ(u)K(u)du and the form-factor minimum of π_{g_θ} on [0, 4M], as in Job 2.

## 1. What is computed

### 1.1 Controls (all must pass before the verdict counts)

- **C0.** The prefix hash is unchanged. The hashes of the script and of `lsa_job2_lorentzian_lock.py` are recorded.
- **C1, N0 reproduced.** The Fresnel factor −iπ²/t² at t ∈ {0.5, 1, 2}:
  - the extrapolation must be within 10⁻⁶ relative, as in Job 2;
  - the three extrapolated values must equal Job 2's recorded values (`results/lsa_job2.json`) to 10⁻¹².
- **C2, the scan reproduced.**
  - Replay Job 2's random stream (seed 20260926): its twenty R and twenty S N1 draws, then scan member 0.
  - At M = 0.3 and θ = 3π/2, the reflected-arena ΔV for the spreads equal2, equal3, equal4 and the form-factor minimum
    must equal Job 2's recorded gap examples (−0.04695294389685013, −0.03370626201948386, −0.021918011164658142;
    π_min 3.962891247012703) to 10⁻¹⁰ relative.
- **C3, N1 reproduced.** For Job 2's first three R members at x = −3, 0 and 3, F_A and F_B must equal Job 2's recorded
  N1 rows to 10⁻¹⁰ relative.

### 1.2 The checks

- **N0.** Recomputed; C1 covers it.
- **N1′, the Euclidean side of Lemma W.** Draw twenty R and twenty S members (S with b ∈ [0.2, 0.3]) from the fresh
  seed **20260927**. Use Job 2's points: x ∈ {−3, −2, −1, −0.5, 0, 0.5, 1, 2, 3} for R, and x ∈ {−3, −1, 0, 1, 3}
  for S.
  - **(a) Two routes.** |F_A − F_B|/|F_B| ≤ 10⁻⁷, as in Job 2.
  - **(b) The analytic second derivative.**
    - F_B″(x) = ∫₀^∞ φ(t) e^{−itx} dt is computed term by term by the same Fourier-weight quadrature as F_B,
      differentiating under the integral sign.
    - It is compared with f(x) computed independently: the closed form for R, and for S the trapezoid rule on the
      uniform grid t_j = j·10⁻³, j < 2²¹, as in `lsa_job2_diag_n1.py`.
    - Required: |F_B″ − f|/|f| ≤ **10⁻⁶**. The diagnostic's value on Job 2's members, 1.9 × 10⁻⁸, shows this is
      reachable with a margin of fifty.
- **N2, the lock scan (the verdict).** Job 2's design:
  - 400 R and 100 S members;
  - θ ∈ {kπ/4 : k = 0, …, 7};
  - M ∈ {3 × 10⁻⁴, 10⁻², 0.3, 1, 3};
  - the same nine spreads.

  The members are drawn from the fresh seed, after N1′'s draws. A counterexample is a rank-one-preferred case
  (ΔV < −10⁻¹² · scale) with min π_{g_θ} ≥ 0 on [0, 4M]. Any counterexample is re-checked at higher resolution
  (4 001 form-factor points, 200 ΔV nodes) before it counts.
- **N2b, the lock identity.** Fifty cases drawn from the fresh stream after N2:
  - the Abel-weight identity must hold to 10⁻⁶;
  - the NNLS representation of K must hold to 10⁻³, as in Job 2.

### 1.3 Recorded, not in the verdict

- **R-N1, Job 2's members.** N1′(a) and (b) on Job 2's own forty N1 members (replayed). Expected to reproduce
  6.0 × 10⁻⁹ and 1.9 × 10⁻⁸.
- **R-D1, the first derivative.** On the fresh N1′ members, compare the analytic F_B′(x) = i∫₀^∞ φ(t) t^{−1} e^{−itx} dt
  (Fourier-weight quadrature) with F_A′(x) = −∫_x^∞ f(v) dv. Use adaptive quadrature of the closed form for R, and
  for S the shifted-grid FFT with Simpson's rule over [x, x + 3000], as for F_A.
- **N3, the reflected arena.** The gap count by M on the fresh scan.

## 2. Decision rules

- **LOCK HOLDS (Lorentzian):** C0–C3 pass, N0, N1′ and N2b pass, and N2 finds zero confirmed counterexamples.
- **LOCK BROKEN:** C0–C3 pass and N2 finds a confirmed counterexample.
- **INCONCLUSIVE:** a control or a check fails, or a part crashes.

## 3. Variation set

- The two families, the eight θ and the five M of §1.2 all enter the verdict.
- The fresh seed is fixed at 20260927.
- **Nothing else changes a verdict.**

## 4. Stated priors (before any computation)

| item | prior |
|---|---|
| Controls C0–C3 pass | 92 % |
| N1′(b), the analytic second derivative, within 10⁻⁶ | 95 % |
| Verdict: LOCK HOLDS / LOCK BROKEN / INCONCLUSIVE | 91 / 2 / 7 % |
| N3: a gap realised on the fresh scan | 90 % |
| N3: the fresh gap is empty at M = 3 × 10⁻⁴ | 85 % |

## 5. What the outcomes mean

- **LOCK HOLDS.** The lock of `thm:lock` holds for the Feynman-regularised Lorentzian spectral action of the one-sided
  cutoff class. This holds for every real-part rule and in every healthy encoding, in particular the repaired
  composition of `RESULTS_2026-09-26_reading_A_lorentzian_repair.md`, whose finite masses lie on the positive axis.
  - The "formally inconclusive" qualifier can then be removed from four places: Reading A's Remark
    `rem:lorentzian-lock` and entry A.29, and the restatement's Remark `rem:lockscope` and open problem (b). Those
    edits are a separate step.
  - The loophole of the literal Krein square (N3) is unaffected: it exists only for the tachyonic literal
    composition.
- **LOCK BROKEN.** A confirmed counterexample contradicts Lemma W's reduction to `thm:lock`. It would be re-examined
  line by line before any interpretation.
- **INCONCLUSIVE.** The failing item is identified, and the label of Job 2 stands as it is.

(Results follow below; nothing above this line was edited after the run.)

## Results (appended 26 September 2026, after the run)

### Files, hashes and deviations

- **Scripts** (sha256 as logged; the files on disk still match):
  - `scripts/llr_common.py` (`26ae155a…`): start-up; it checks the prefix `b706dfe9…8e10`, and the run logged PASS;
  - `scripts/llr_rerun.py` (`2185b8c2…`).
- **Imported and recorded:** `lsa_job2_lorentzian_lock.py` (`b0fd81c7…`, the Job 2 script whose functions are copied)
  and `lsa_job2_diag_n1.py` (`12968f7d…`).
- **Log:** `results/llr_rerun_run1_output.txt` (one run, started 22:06:24, 3 670 s, no crashes).
- **Record:** `results/llr_rerun.json`.
- **Runtime:** CPython 3.12.14, numpy 2.5.3, scipy 1.18.1.
- **Deviations:** none.

### Verdict under the frozen rules: **LOCK HOLDS (Lorentzian)**

**Controls (all pass).**

| control | result | rule |
|---|---|---|
| C0 | prefix hash PASS; imported hashes recorded | — |
| C1, N0 reproduced | the Fresnel factor −iπ²/t² holds to 9.0 × 10⁻¹¹, 3.8 × 10⁻¹¹ and 5.5 × 10⁻¹¹ at t = 0.5, 1, 2; the values are **identical** to Job 2's (difference 0) | 10⁻⁶ and 10⁻¹²: PASS |
| C2, the scan reproduced | member 0 of Job 2's scan at M = 0.3, θ = 3π/2: reflected ΔV −0.04695294389685, −0.033706262019484, −0.021918011164658 and π_min 3.962891247012703, **identical** to Job 2's recorded gap examples (difference 0) | 10⁻¹⁰: PASS |
| C3, N1 reproduced | F_A and F_B for Job 2's first three R members at x = −3, 0, 3 are **identical** to Job 2's rows (difference 0) | 10⁻¹⁰: PASS |

So the copied code reproduces Job 2 bit for bit wherever Job 2 recorded a number.

**Checks.** The rows marked "fresh" use seed 20260927.

| check | result | rule |
|---|---|---|
| N1′(a), two routes (fresh) | largest \|F_A − F_B\|/\|F_B\| = **4.4 × 10⁻⁹** over 180 R and 100 S evaluations | 10⁻⁷: PASS |
| N1′(b), analytic second derivative (fresh) | the proper-time ∫φ(t)e^{−itx}dt equals the independently computed f to **3.0 × 10⁻⁸** | 10⁻⁶: PASS |
| N2, the lock scan (fresh) | 180 000 cases (500 cutoffs × 8 θ × 5 M × 9 spreads); **90 000 rank-one preferred, 0 counterexamples**, 0 confirmed; zero at every M (18 000 preferred at each) | zero required: PASS |
| N2b, the lock identity (fresh draws) | the Abel-weight identity holds to **1.9 × 10⁻¹⁴** (50 cases); the NNLS representation of K reaches 4.5 × 10⁻⁴ | 10⁻⁶ and 10⁻³: PASS |

**Recorded (not in the verdict).**
- **R-N1, Job 2's own N1 members, replayed.** The two routes agree to 5.97 × 10⁻⁹ and the analytic second derivative
  to 1.93 × 10⁻⁸. These are exactly Job 2's number and the diagnostic's number.
- **R-D1, the first derivative.** The analytic F_B′ = i∫φ t⁻¹e^{−itx}dt against F_A′ = −∫_x^∞ f dv, on the fresh
  members: **1.05 × 10⁻⁸**. The two routes to F therefore also agree at the level of the first derivative.
- **N3, the reflected arena (fresh).** 90 000 cases prefer rank one there, and **8 333** of them have a healthy form
  factor.

  | M | 3 × 10⁻⁴ | 10⁻² | 0.3 | 1 | 3 |
  |---|---|---|---|---|---|
  | gap cases (fresh) | **0** | 75 | 1 650 | 3 953 | 2 655 |
  | gap cases (Job 2) | 0 | 46 | 1 469 | 3 626 | 2 574 |

  It is again empty at the physical scale and opens only as the Majorana mass approaches the cutoff.

### What the result means (§5, the pre-registered case LOCK HOLDS)

- **The lock holds for the Lorentzian spectral action of the one-sided class.** This is the Feynman-regularised
  spectral action of the Dang–Wrochna class, f(x) = ∫₀^∞ φ(t)e^{−itx}dt.
  - It holds for every real-part rule and in every healthy encoding.
  - In particular it holds in the repaired composition, whose finite masses lie on the positive axis.
  - Preferring the rank-one (Standard-Model) Majorana orientation still requires a negative gauge form factor below
    about 2m_R.
- **Two independent scans agree.** Job 2's 500 cutoffs and this protocol's fresh 500 both give 0 counterexamples in
  90 000 rank-one-preferred cases.
- **The finite-difference problem is resolved.** The analytic check shows that N1's failure in Job 2 was a tolerance
  problem of the finite-difference method, not a failure of Lemma W.
- **The "formally inconclusive" qualifier can now be removed** from four places. That is a separate step, not done
  here:
  - Reading A's Remark `rem:lorentzian-lock` and entry A.29;
  - the restatement's Remark `rem:lockscope`, open problem (b) and conclusion.
- **The literal Krein square's loophole (N3) is unchanged.** It exists only for the tachyonic literal composition and
  is empty at the physical scale.
- **The vacuum orientation is still not supplied.**

### Stated priors against outcomes

| item | prior | outcome |
|---|---|---|
| Controls C0–C3 pass | 92 % | yes (bit-identical reproduction) |
| N1′(b) within 10⁻⁶ | 95 % | yes (3.0 × 10⁻⁸) |
| LOCK HOLDS / LOCK BROKEN / INCONCLUSIVE | 91 / 2 / 7 % | **LOCK HOLDS** |
| N3: a gap realised on the fresh scan | 90 % | yes (8 333) |
| N3: the fresh gap empty at M = 3 × 10⁻⁴ | 85 % | yes |

## Erratum (30 October 2026, spectral-action audit; not part of the frozen protocol or of the run)

Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 (a DRIFT item), confirmed by a verifier.
No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.

- **The class's condition.** The one-sided class f(x) = ∫₀^∞ φ(t)e^{−itx}dt of l.205–206 needs φ smooth,
  exponentially decaying and vanishing to second order at t = 0 (φ(0) = φ′(0) = 0), so that the real cutoffs g_θ
  satisfy the hypothesis of `thm:lock`. Outside that condition the constant-mass density diverges. The conclusions
  at l.138–139 and l.205–206 are statements about the class with the condition, as the lock paper's
  `rem:lorentzian-lock` states it; the restatement's `rem:lockscope` (iii) now states it too.
