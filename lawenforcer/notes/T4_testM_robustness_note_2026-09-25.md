# Test T4: robustness of Test M's PASS-SHARP under improved thresholds and a principled transition scale — frozen protocol (25 September 2026)

*Written for `FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md` (T4) and frozen at creation, before any T4 computation.
T4 uses T2's machinery and some of its numbers as declared inputs; those numbers (§0.2) are read from T2's completed
central running in `results/dt2_run_run1_output.txt`, which was finished when this protocol was written. Everything
above the marker line at the end of this protocol is frozen. Results are appended below it.*

## 0. Purpose, rules and inputs

### 0.1 The question

Is Test M's PASS-SHARP (`RESULTS_2026-09-25_mpp_parity_top_mass.md`: n* = 1.55834, M_t = 173.528 GeV, bound
1.301 GeV, Δ_th = 0.721 GeV from W1b, cap met exactly) stable once its two dominant approximations are improved?
- **(a) Heavy thresholds at m_R.** Test M matches λ at m_R with the tree Schur complement λ_h − λ_hs²/λ_s of the heavy
  singlet, from quartics run with a reduced scalar content, and removes every other heavy state at tree level. Its
  matching-scale variants failed (W3a: λ_s(m_R/3) < 0; W3b: no fit).
- **(b) The transition scale.** Test M takes k_tr = M̄_Pl = 2.435 × 10¹⁸ GeV, and its Δ_th is dominated by W1
  (k_tr × 10^{±1}).

### 0.2 What T2 established that T4 uses (declared inputs)

From `RESULTS_2026-09-25_T2_planck_orientation.md` (the full one-loop running of the 22 quartics of the LRT content
from zero at k_tr, along Test M's central trajectory, with f_L = f):
- the full-content running reproduces VA and the engine's boxes exactly, but its values of the three tracked
  combinations differ from the engine's reduced-content ones at m_R: λ_h: 0.004729 against 0.006905;
  λ_hs: 0.055884 against 0.058649; λ_s: 0.149015 against 0.158549;
- at m_R: (α, β) = (c_tR, c_qR) = (−0.037819, +0.186835), λ₀ = α + β = 0.149015, so J's window for aligning the
  condensate by the (1,1,3) triplet is c_T ∈ (β, 2λ₀) = (0.186835, 0.298030);
- π2R = +0.125618 (the light doublet is down-type), λ_T = −0.087870, and 4c_Φ1 + c_Φ2 = −0.060 (the bidoublet quartic is
  negative along the two-doublet direction).

### 0.3 Rules

1. **Freezing** as for T1–T3 (prefix sha256 up to and including the marker line).
2. **Files.** Scripts `scripts/dt4_*.py`, each checking this prefix hash; logs `results/dt4_*_runN_output.txt` (one per
   run, failed runs kept); records `results/dt4_*.json`.
3. **Imported code, unchanged, hashes checked:** `pt_engine.py` (726a5fa3…), `pl_common.py` (d3e794ce…),
   `jl_common.py` (125ebbf0…), `mp_common.py` (9b357228…), `dt2_quartics.py` (T2's module, fcc2e27f…).
   - **Declared run-time rebinding (this process only):** `pt_engine.down_run` is replaced by a function that is the
     engine's non-`v3` branch line for line except for the matched quartic, which becomes
     λ(μ_m) = λ_h − λ_hs²/(λ_s − c_T/2) + δ with the numbers c_T and δ carried in `cfg` (defaults 0). With c_T = δ = 0 it
     reproduces the engine exactly (control K-T4-0). The `v3` branch (W4) calls the original function and adds δ to
     the matched quartic.
   - `pl_common`'s rebinding of `upper_start` and `jl_common.swap_content` are in force, as in Test M.
4. **Variants** outside §4 may be reported but cannot change a verdict.

### 0.4 Inputs

Test M's (`results/mp_run.json`), unchanged: PDG inputs, Buttazzo et al. matching, m_ν3 = 0.050 eV target, content
LRT, parity, the multiple-point condition (all tracked quartics zero and β_λh = 0 at k_tr).

## 1. The improved treatments

### 1.1 (a) Heavy thresholds: full-content running plus one-loop matching

- **Full-content running.** The 22 quartics of the LRT content are run from zero at k_tr to the matching scale μ_m
  along the trajectory with T2's machinery (`dt2_quartics.Beta`, f_L = f). The tracked combinations λ_h = c_Φ1,
  λ_hs = (c_π1R + c_π2R)/2 and λ_s = c_tR + c_qR are taken from this running.
- **One-loop matching (Coleman–Weinberg, MS-bar, Landau gauge).**
  - The tree potential at μ_m is the full potential on the 46 real fields of `dt2_quartics`: the 22 running quartics;
    declared masses; and the vacuum term of §1.3.
  - Its one-loop effective potential V₁ = Σ_heavy n_i m_i⁴(ln(m_i²/μ_m²) − C_i)/(64π²) sums over the heavy states:
    - heavy scalar eigenvalues of the 46 × 46 Hessian (n = 1, C = 3/2);
    - heavy vector eigenvalues of the 21 × 21 mass matrix (n = 3, C = 5/6);
    - the heavy Majorana eigenvalue of the third-family neutrino block ((0, y_νh/√2), (y_νh/√2, f s)) (n = −2, C = 3/2).
  - "Heavy" means m² > (0.1 w)² at the point considered (w = 2m_R/g_R, the ν_R vev). The light states (h, the
    Goldstones, W, Z, the top and the light neutrino) are common to the SM effective potential and cancel in the
    matching.
  - At each h along the light up-type direction, the heavy radial fields (s, and τ in M3) are minimised; V_eff(h) is
    evaluated for h/w ∈ {0.01, 0.02, …, 0.08}. λ_eff is 4 × the h⁴ coefficient of a least-squares polynomial in h² of
    degree 4.
  - The light direction is the neutral component of the Φ column paired with the ν_R direction of X_R. It is
    identified numerically as the component of that column that leaves nine massless vectors.
  - δ ≡ λ_eff^{1-loop} − (λ_h − λ_hs²/(λ_s − c_T/2))_{engine}. It carries both the full-content running and the one-loop
    thresholds, and it is applied through the rebinding.
- **Self-consistency.** δ is held fixed during a fit and recomputed at the fitted solution; the fit is repeated until
  δ changes by less than 10⁻⁶ (at most 5 iterations).
- **The declared heavy spectrum at the vacuum (central values).**
  - The coloured components of X_R, all of X_L, the down-type doublet h_d and both triplets at m_R.
  - The mass parameters are solved so that the lightest state of each of these sets has that mass.
  - The ν_R mass parameter m_X² is solved so that s = w is the minimum of the one-loop potential at h = 0.
  - The h_u mass parameter is tuned to make h light (its value does not enter λ_eff).
  - The heavy vectors (W_R, Z′, the leptoquark vectors), the singlet s and N take the masses the couplings give them.
- **Consistency (d′) replaces Test M's (d):** at the fitted solution the one-loop potential has its s-minimum at w
  with positive curvature, and every heavy scalar mass² is positive. Test M's (a), (b) and (c) are kept unchanged.

### 1.2 (b) The transition scale

- **Choice: k_tr = M_Pl = G^{−1/2} = 1.2209 × 10¹⁹ GeV.**
- **Rationale.**
  - It is the scale at which the dimensionless gravitational coupling G k² reaches 1. In the asymptotic-safety
    picture the transition to the fixed-point regime occurs where g(k) = G k² reaches g* = O(1), i.e. at
    k_tr = √g* · M_Pl.
  - It is also the scale at which Froggatt and Nielsen placed the second vacuum of the multiple-point principle, and
    the one used by the SM criticality literature (Buttazzo et al., eq. (61)).
  - The reduced mass M̄_Pl = M_Pl/√(8π) is the scale of the gravitational coupling in the action, not the scale at
    which it becomes strong.
- **Variation band (replaces W1a, W1b):** g* ∈ [0.3, 1.5], i.e. k_tr = √g* M_Pl ∈ [0.548, 1.225] M_Pl
  (W1a′ = 6.687 × 10¹⁸ GeV, W1b′ = 1.4953 × 10¹⁹ GeV).

### 1.3 The vacuum sector: two readings of Test M

- **M1, the declared vacuum (Test M as computed; primary).**
  - The (1,1,3) triplets are inert (no X–triplet cubic).
  - The ν_R orientation is imposed by the declared term κ(t_R² − q_R) + κ(t_L² − q_L), which vanishes on the rank-one
    line and so leaves λ_s unchanged. This is the programme's sec. 9 EFT form, and the D5 constraint written as a
    potential term.
  - κ is fixed by the declared mass of the coloured X_R states (§1.1).
- **M3, the triplet-generated vacuum (the reading in Test M's own motivation, §0.1 there).**
  - The orientation is supplied by tree exchange of the (1,1,3) triplet with c_T = μ_T²/4m_T² inside J's window,
    at c_T = 0.242432 (the midpoint of the window of §0.2).
  - At tree level this lowers the ν_R-line quartic: λ_s → λ_s − c_T/2. This enters the Schur complement.
  - The triplet mass is m_T = 8|m_X| (J's decisive M² = 64). The minimisation over τ in the one-loop matching includes
    the corrections beyond the heavy-triplet limit.

## 2. What is run

| label | model | k_tr | matching | role |
|---|---|---|---|---|
| T4.0 | Test M | M̄_Pl | engine (tree, reduced running) | control K-T4-0: reproduces n* = 1.55834, M_t = 173.528 GeV |
| T4.A | M1 | M̄_Pl | full running, tree Schur | diagnostic: the running improvement alone |
| T4.B | M1 | M̄_Pl | full running + one loop | diagnostic: (a) alone; with W3a and W3b |
| T4.C | Test M | M_Pl | engine | diagnostic: (b) alone; with W1a′ and W1b′ |
| **T4.P** | **M1** | **M_Pl** | **full running + one loop** | **the verdict: (a) and (b) together, full variation set** |
| T4.T | M3 | M_Pl | full running + one loop | recorded: the triplet-generated vacuum; c_T at the window midpoint, with the threshold β and 0.95 × 2λ₀ as variants |

## 3. Decision rules (Test M's §5, applied to T4.P)

- **Variation set of T4.P** (16 variants, each refitting n* to M_h = 125.20 GeV, with the δ iteration):
  - W1a′, W1b′ (the k_tr band);
  - W2, W3a, W3b, W4, W5, W6a, W6b, W7a, W7b, W8, W10, W11 (Test M's). In W10 and W11 the content changes the gauge
    running as in Test M, and δ is computed with the LRT heavy spectrum (declared approximation);
  - W12a, W12b: every declared heavy mass × 3 and ÷ 3.
- **Δ_th(M_t)** = max |M_t,variant − M_t,central| over the consistent variants (Test M's (a), (b), (c) and (d′)).
- **Robustness cap:** more than 3 of the 16 variants inconsistent or without a fit gives INCONCLUSIVE.
- **Labels, exactly as Test M:**
  - **PASS** if the central fit exists and is consistent, the cap is respected, Δ_th ≤ 5 GeV and
    |M_t − 172.57| ≤ 2 × 0.29 + Δ_th; **PASS-SHARP** if moreover Δ_th ≤ 1 GeV, **PASS-WEAK** otherwise;
  - **FAIL** if the central fit exists and is consistent, the cap is respected, Δ_th ≤ 5 GeV and the deviation exceeds
    the bound, or if no n* exists in [0.25, 4.0];
  - **INCONCLUSIVE** otherwise.
- **The T4 verdict** is T4.P's label. T4.A, T4.B and T4.C are reported with the same rules on their smaller variant
  sets (the numbers, not verdicts). T4.T is reported with the same rule on its three c_T values, as the recorded label
  of the triplet-generated reading.
- **Fit procedure:** secant iteration on M_h(n) − 125.20 GeV from Test M's n* (n₁ = n* − 0.02), to 10⁻⁴ GeV; if it
  fails, Test M's bracket search and grid (`mp_common.fit`'s rule).

## 4. Controls

- **K-T4-0.** Hashes; the rebinding with c_T = δ = 0 reproduces Test M's central fit (n* to 10⁻⁵, M_t to 10⁻³ GeV).
- **K-T4-1.** The matching module at μ_m, with V₁ switched off, reproduces the tree Schur complement of the same
  couplings to 10⁻⁸ (M1) and λ_h − λ_hs²/(λ_s − c_T/2) to 10⁻³ relative in the heavy-triplet limit (M3, m_T = 30|m_X|).
- **K-T4-2.** At the vacuum: 9 exactly massless vectors (gluons and photon; W and Z massless at h = 0 too, so 12 at
  h = 0 and 9 at h ≠ 0); W_R mass = m_R to 10⁻¹⁰; Goldstone count of the heavy breaking (9) among the scalar zero
  eigenvalues at h = 0.
- **K-T4-3.** μ_m-independence at one loop, as a check of the matching (recorded; not a verdict condition). At Test M's
  central solution (fixed unknowns and n), the predicted M_h is computed with the PS segment run to μ_m = m_R/3, m_R and
  3m_R, once with the engine's tree matching and once with T4.B's matching; the one-loop spread should be the smaller.

## 5. Stated priors (before any T4 computation)

Drafting estimates (not computed):
- **The full-content running** lowers λ(m_R) by about 0.0014, which moves M_h down by about 0.6 GeV at fixed n and M_t
  up by about 0.25 GeV after the refit.
- **The one-loop thresholds** are of order 10⁻³ in λ, a few tenths of a GeV in M_t.
- **Moving k_tr from M̄_Pl to M_Pl** (a factor 5) raises M_t by about 0.5 GeV (interpolating Test M's W1b) and narrows
  the k_tr band. So the deviation grows to about 1.5 GeV while Δ_th falls towards the α_s variants (about 0.4 GeV),
  which would make T4.P a FAIL.
- **In M3, c_T ≥ β ≈ 0.19** halves the singlet quartic or worse. The Schur shift λ_hs²/(λ_s − c_T/2) then grows from
  0.022 to 0.05–0.09, which needs a much smaller n and a top several GeV heavier.

| item | prior |
|---|---|
| controls pass | 85 % |
| T4.P: PASS-SHARP / PASS-WEAK / FAIL / INCONCLUSIVE | 15 / 10 / 55 / 20 % |
| T4.B cures W3a and W3b (consistent, with a fit) | 60 % |
| T4.T (triplet-generated vacuum): FAIL | 90 % |

(Results follow below; nothing above this line was edited after the run.)


## Results (appended 25 September 2026, after the runs)

### Files, hashes and deviations

- **Scripts:** `scripts/dt4_run.py` (the driver: controls, fits, collection) and `scripts/dt4_match.py` (the matching
  module and the declared rebinding), with `scripts/dt_common.py`. The recorded diagnostics are `scripts/dt4_diag_rg.py`,
  `scripts/dt4_diag_w3.py`, `scripts/dt4_diag_w12a.py` and `scripts/dt4_diag_t4t.py`.
- **Logs:**
  - `results/dt4_controls_run1_output.txt`;
  - fits run 1: `results/dt4_fits_p{1,2,3,4}_run1_output.txt` (kept);
  - fits run 2: `results/dt4_fits_p{1,2,3,4}_run2_output.txt`;
  - the collection: `results/dt4_collect_run1_output.txt`;
  - diagnostics: `results/dt4_diag_rg_run1_output.txt`, `results/dt4_diag_w3_run1_output.txt`,
    `results/dt4_diag_w12a_run1_output.txt`, `results/dt4_diag_t4t_run1_output.txt`.
- **Records:**
  - `results/dt4_controls.json`;
  - `results/dt4_job_<job>.json` (run 2; run 1's copies are in `results/dt4_run1_records/`);
  - `results/dt4_m3limit.json` and `results/dt4_collect.json`;
  - the cached one-loop tables `results/dt4_beta_tables_fcc2e27f7d6a.npz` (T2's machinery, `dt2_quartics.py`
    `fcc2e27f…`).
- **Hashes.** Every run checks the frozen prefix (`0f06fc2b…74be1`) and the five imported modules (all PASS). The
  declared rebinding of `pt_engine.down_run` is in force in every fit process and in none of the engines' files.
- **Run 1 → run 2.** All fit jobs were rerun after four implementation fixes. The frozen rules did not change; the
  code paths of the jobs that converged in run 1 are unchanged, and those jobs reproduce their run-1 numbers.
  1. **(d′), the heavy-scalar check (a bug).**
     - Run 1 took every eigenvalue of the tree Hessian at s = w *after* the one-loop re-tuning of m_X². There the
       nine would-be Goldstones of X_R sit at mass² = −(one-loop tadpole). So the check failed whenever the tadpole
       was positive. It excluded W12a (min m² = −9.9 × 10⁻³ w²).
     - Run 2 checks the heavy states only, which is what (d′) says:
       - the declared-mass Hessian at the tree vacuum;
       - the re-tuned Hessian on the complement of the gauge-orbit directions and the light up column.
     - `results/dt4_diag_w12a_run1_output.txt` confirms that at W12a's solution the tree Hessian has no negative
       eigenvalue (its minimum is 0, from the Goldstones and the light doublet).
  2. **The fallback path (a bug).**
     - Run 1 called `mp_common.fit` and then re-solved at its n* from the failed secant's state. This crashed
       T4.P:W3a and T4.B:W3a, and stopped process 4 before T4.B:W3b, T4.C, T4.T and `m3limit` ran.
     - Run 2 applies the same rule (bracket (1.30, 1.65) widened by 0.15 up to six times, then the grid 0.25–4.0,
       then brentq) with the caller's continuation state. A failing job is recorded and its process continues.
  3. **W4 (an undefined case, now declared).**
     - The v3 trajectory removes s and N above μ_m, so the engine's Schur complement at μ_m is 0/0 and run 1's δ was
       NaN.
     - Run 2 defines δ for W4 as λ_eff^{1L} minus the v3 branch's own tree matched quartic, which is its Schur
       complement at M_s run to μ_m. λ_eff^{1L} is computed on the same unknowns without v3, with all fields present
       at μ_m.
     - The matched quartic is then λ_eff^{1L}, as in every other variant. W4 differs only through v3's stepwise
       running of the gauge couplings and Yukawas.
  4. **Bookkeeping.** `dt_common.py` gained the later protocols' entries during the session.
- **δ₀.** The δ iteration starts from δ = 0 in every job, as in run 1. The protocol fixes no starting value, and the
  converged δ does not depend on it (the jobs converge to |Δδ| < 10⁻⁶ in two to four steps).

### Controls

| control | result |
|---|---|
| K-T4-0 (a) | the rebound `down_run` with c_T = δ = 0 equals the engine's at Test M's central point: max \|Δy\| = 0 → **PASS** |
| K-T4-0 (b) | the fit reproduces Test M: n* = 1.5583387 (1.558339), M_t = 173.527656 GeV (173.52766) → **PASS** |
| K-T4-1 (M1) | tree λ_eff of the matching module −0.0162287582 against the full-running Schur complement −0.0162287582 (difference 4 × 10⁻¹¹) → **PASS** |
| K-T4-1 (M3) | at m_T = 30\|m_X\|: −0.10775643 against the heavy-triplet formula −0.10761351, relative 1.3 × 10⁻³ against the frozen tolerance 10⁻³ → **FAIL at its tolerance** (see `m3limit` below: the difference is the finite-m_T correction) |
| K-T4-2 | massless vectors: 12 at h = 0, 9 at h ≠ 0; W_R mass exact; 13 scalar zero modes at h = 0 (9 Goldstones and the massless up doublet) → **PASS** |
| K-T4-3 (recorded) | M_h at Test M's central unknowns with the matching at m_R/3, m_R, 3m_R: engine tree 129.34 / 125.20 / 121.49 GeV, full running plus one loop 130.26 / 125.11 / 120.66 GeV. The spreads are 7.86 and 9.60 GeV, so **the one-loop spread is not the smaller** |

- **K-T4-1 (M3)** concerns only the recorded T4.T. The verdict (T4.P) uses M1, whose check passes.
- **K-T4-3 does not isolate the λ matching.** Two diagnostics show why:
  - `results/dt4_diag_w3_run1_output.txt`: at T4.P's central unknowns, moving μ_m by 3^{±1} moves the tree gauge matching by
    about 1.6 in α₁⁻¹ and moves M_t(out) to 178.95 and 169.94 GeV. That is ±4.5 GeV, and it dominates M_h's spread.
  - `results/dt4_diag_rg_run1_output.txt`: the λ matching itself is locally RG-consistent to −6.0 × 10⁻⁴ per e-fold
    at the central point, which is −0.095 in units of 1/16π², about 0.2 GeV in M_h per factor of 3 in μ_m. Its
    pieces:
    - the explicit μ-dependence of λ_eff^{1L} is −3.22 × 10⁻³;
    - the running of the tree couplings contributes +1.90 × 10⁻³;
    - the SM β_λ is −7.2 × 10⁻⁴.

### T4.P, the verdict: (a) and (b) together (k_tr = M_Pl, full running plus one-loop matching)

| variant | n* | M_t (GeV) | shift from central | consistent |
|---|---|---|---|---|
| **central** | 1.604667 | **174.2400** | — | yes (δ = −1.771 × 10⁻³) |
| W1a′ (k_tr = 6.687 × 10¹⁸) | 1.589537 | 173.9698 | −0.270 | yes |
| W1b′ (k_tr = 1.4953 × 10¹⁹) | 1.608900 | 174.3361 | +0.096 | yes |
| W2 | 1.597854 | 174.1919 | −0.048 | yes |
| W3a (μ_m = m_R/3) | 2.035654 | 170.1394 | (−4.101) | **no**: (d′) fails. The only fit lies on a branch where the singlet's one-loop curvature is negative (−0.070) and a heavy scalar is tachyonic (−0.084 w²). Test M's own (d) fails there too (λ_s(m_R/3) < 0) |
| W3b (μ_m = 3m_R) | — | — | — | **no fit**: Q solutions exist on the grid only at n = 0.25 and 0.50, with M_h − 125.20 = +38.0 and +31.4 GeV, as in Test M |
| W4 (v3) | 1.633158 | 174.2937 | (+0.054) | **no**: Test M's (c) fails. In the v3 branch the Schur complement (negative) stands for λ_h below M_s, as in Test M |
| W5 | 1.606530 | 174.3570 | +0.117 | yes |
| W6a (α_s = 0.1171) | 1.590888 | 173.8648 | −0.375 | yes |
| W6b (α_s = 0.1189) | 1.618368 | 174.6159 | +0.376 | yes |
| W7a | 1.601354 | 174.2059 | −0.034 | yes |
| W7b | 1.607970 | 174.2742 | +0.034 | yes |
| W8 | 1.637354 | 174.1958 | −0.044 | yes |
| W10 (LR0) | 1.578933 | 174.0754 | −0.165 | yes |
| W11 (LR) | 1.615748 | 174.3005 | +0.061 | yes |
| W12a (heavy masses × 3) | 1.662905 | 173.4437 | **−0.796** | yes (run 2; see deviation 1) |
| W12b (heavy masses ÷ 3) | 1.588763 | 174.4576 | +0.218 | yes |

- **Δ_th = 0.796 GeV** (W12a). **Excluded: 3 of 16** (W3a, W3b, W4), so the cap is respected, met exactly as in Test
  M.
- **Deviation:** |174.240 − 172.57| = 1.670 GeV, against the bound 2 × 0.29 + 0.796 = **1.376 GeV**.
- **T4 verdict: FAIL** (by 0.29 GeV).
- **What run 1 would have given.** Its (d′) check wrongly excluded W12a, and two jobs crashed, so it would have counted
  4 exclusions and given INCONCLUSIVE. That label was an artefact of implementation errors, not of the rules (see the
  deviations).

### The diagnostic runs: where the shift comes from

| run | model | k_tr | matching | M_t (GeV) | n* | shift from Test M |
|---|---|---|---|---|---|---|
| T4.0 (= Test M) | Test M | M̄_Pl | engine (tree, reduced running) | 173.5277 | 1.558339 | — |
| T4.A | M1 | M̄_Pl | full running, tree Schur | 173.7097 | 1.544804 | +0.18 |
| T4.B | M1 | M̄_Pl | full running + one loop | 173.5655 | 1.555528 | +0.04 |
| T4.C | Test M | M_Pl | engine | 174.0194 | 1.620797 | +0.49 |
| **T4.P** | **M1** | **M_Pl** | **full running + one loop** | **174.2400** | 1.604667 | **+0.71** |

- The collection step's labels for the diagnostic runs are numbers, not verdicts (§3).
  - T4.C: FAIL, with deviation 1.449 against 0.58 + 0.191.
  - T4.B: INCONCLUSIVE, because both of its variants are excluded, so it has no Δ_th.
  - T4.T: INCONCLUSIVE, because its central fit is inconsistent.

- **(a) Heavy thresholds.**
  - The full-content running alone raises M_t by 0.18 GeV. It lowers λ at m_R by about 1.4 × 10⁻³, as T2 found.
  - The one-loop thresholds take back 0.14 GeV (δ = −2.9 × 10⁻⁴ at M̄_Pl).
  - At M̄_Pl the improved treatment leaves Test M's number almost unchanged: 173.57 against 173.53 GeV. Its deviation,
    0.996 GeV, would still be inside Test M's own bound of 1.301 GeV.
- **(b) The transition scale.**
  - Moving k_tr from M̄_Pl to M_Pl, a factor of 5.0, raises M_t by 0.49 GeV with the engine's matching (T4.C). With
    the improved matching it rises by 0.71 GeV (T4.P).
  - T4.C's k_tr band gives 173.83 and 174.09 GeV at W1a′ and W1b′ (−0.19, +0.07).
- **So the FAIL comes from (b).**
  - The pre-registered principled scale, M_Pl, where Gk² = 1, moves the prediction out of its bound.
  - The threshold improvements, (a), are small and nearly cancel.
  - This is the same sensitivity as the SM's own multiple-point pair: 172.62 → 174.21 GeV between M̄_Pl and M_Pl
    (`DIAGNOSIS.md` §1).
- **T4.B's W3 variants.**
  - W3a is inconsistent in the same way as T4.P's: n* = 1.884, M_t = 170.39 GeV, (d′) false.
  - W3b has no fit: the grid values at n = 0.25 and 0.50 are +34.1 and +28.9 GeV.
  - So the one-loop matching does **not** cure the W3 variants. The obstruction is in the gauge and Yukawa sector at
    fixed unknowns (`dt4_diag_w3`):
    - with the matching scale moved, the Q solve from the central unknowns fails, with the probe δ as well;
    - the only W3a fits lie on a branch where the ν_R vacuum is unstable.

### T4.T, the triplet-generated vacuum (M3; recorded)

| c_T | n* | M_t (GeV) | δ | consistent |
|---|---|---|---|---|
| 0.186835 (threshold β) | 1.472321 | 176.0473 | −3.1 × 10⁻⁴ | no: (d′) fails |
| 0.242433 (window midpoint, central) | 1.861736 | 170.7422 | +5.19 × 10⁻² | no: (d′) fails |
| 0.283129 (0.95 × 2λ₀) | 1.128728 | 180.5762 | +0.44 (not converged in six iterations: +0.095, …, +0.372, +0.442) | no: (d′) fails (min m² ≈ −32 w² at the solution) |

- **Recorded label: INCONCLUSIVE** (the central fit is inconsistent).
- **Why: the frozen c_T values sit below the radiative β at k_tr = M_Pl** (`results/dt4_diag_t4t_run1_output.txt`).
  - The window (β, 2λ₀) = (0.187, 0.298) was taken from T2's central running at M̄_Pl. At k_tr = M_Pl the longer
    running makes β(μ_m) = 0.257 (at the threshold run) and 0.283 (at the midpoint run), so c_T < β.
  - J's condition D1 then fails. The six coloured X_R states of the second SU(2)_R column (the spread direction) are
    tachyonic at the tree vacuum: −0.070 and −0.040 w².
  - The radiative triplet quartic is also negative there (λ_T = −0.106 and −0.104), as T2 found.
- **So T4.T as frozen tests a misaligned vacuum.** This is a design slip of the protocol: the window was not rescaled to
  the k_tr used. It is not a statement about M3 inside its own window.
- **A second weakness at the midpoint.** The first δ is +0.049: the one-loop λ_eff is +0.006 against −0.043 from the
  heavy-triplet formula. The triplet at m_T = 8|m_X| lies about 13 m_R above the matching scale, so one-loop matching
  at m_R carries large logarithms there. The heavy-triplet Schur formula is a poor guide when λ_s − c_T/2 is small.

### Recorded: `m3limit` (K-T4-1's M3 tolerance)

The M3 tree matching against the heavy-triplet formula, λ_h − λ_hs²/(λ_s − c_T/2), at Test M's central point with
c_T at the midpoint (`results/dt4_m3limit.json`):

| m_T / \|m_X\| | 8 | 15 | 30 | 60 | 120 | 240 |
|---|---|---|---|---|---|---|
| relative difference | −2.0 × 10⁻² | −5.4 × 10⁻³ | −1.33 × 10⁻³ | −3.3 × 10⁻⁴ | −8.3 × 10⁻⁵ | −2.1 × 10⁻⁵ |
| × (m_T/30\|m_X\|)² | −1.42 × 10⁻³ | −1.35 × 10⁻³ | −1.33 × 10⁻³ | −1.32 × 10⁻³ | −1.32 × 10⁻³ | −1.32 × 10⁻³ |

- The difference falls exactly as 1/m_T². So the module converges to the heavy-triplet limit.
- K-T4-1's frozen tolerance of 10⁻³ at m_T = 30|m_X| was below the finite-mass correction there, 1.3 × 10⁻³. The
  control's FAIL is a mis-set tolerance, not a defect of the module.
- At the model's own m_T = 8|m_X| the tree correction is 2 %.

### Stated priors against outcomes

| item | prior | outcome |
|---|---|---|
| controls pass | 85 % | K-T4-0 and K-T4-2 pass. K-T4-1 passes for M1 and misses its 10⁻³ tolerance for M3 (1.3 × 10⁻³; M3 is recorded only). K-T4-3 (recorded): the one-loop spread is not the smaller, for the reason given above |
| T4.P: PASS-SHARP / PASS-WEAK / FAIL / INCONCLUSIVE | 15 / 10 / 55 / 20 % | **FAIL** |
| T4.B cures W3a and W3b | 60 % | **no** (W3a inconsistent, W3b no fit) |
| T4.T FAIL | 90 % | INCONCLUSIVE (inconsistent, misaligned: see above) |

The drafting estimates of §5 held in direction and roughly in size:
- the full running: +0.18 GeV against about +0.25 GeV;
- the thresholds: −0.14 GeV, "a few tenths";
- M_Pl: +0.49 GeV against about +0.5 GeV;
- the deviation: 1.67 against about 1.5 GeV.

Δ_th came out 0.80 GeV, set by the heavy-mass variant W12a, not by the α_s pair (±0.38) as drafted.

### What T4 means

- **Test M's PASS-SHARP is not robust.**
  - With both improvements and the pre-registered principled transition scale, the prediction is
    M_t = 174.24 ± 0.80 GeV at M_h = 125.20. It misses 172.57 ± 0.29 by 1.67 GeV against a bound of 1.38.
- **Where the dependence sits.**
  - Test M's agreement depends on taking k_tr at the reduced Planck mass.
  - The improved thresholds are not the issue.
  - The choice between M̄_Pl and M_Pl is not covered by either variation band. It moves M_t by as much as the whole
    bound.
- **What the magnitude "prediction" is not.** Until a principle fixes k_tr, the Planck-critical magnitudes carry an
  uncertainty of about 1 GeV in M_t. This is the diagnosis's point 3 ("close" is mostly the SM's near-criticality),
  now with numbers from the construction's own model.
- **The robustness cap is again met exactly** (W3a, W3b, W4). The matching-scale variants cannot be fitted on the
  physical branch in either treatment.
