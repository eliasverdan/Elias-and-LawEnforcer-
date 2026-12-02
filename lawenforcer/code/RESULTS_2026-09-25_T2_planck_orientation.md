# Test T2: orientation and one-sidedness under Planck-critical boundary data — frozen protocol (25 September 2026)

*Written for `FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md` (T2) and frozen at creation, before any T2 computation.
Everything above the marker line at the end of this protocol is frozen. Results are appended below it; deviations
are recorded there as deviations, and the verdict under the frozen rules is always reported first.*

## 0. Purpose, rules and inputs

### 0.1 The question

Test M (`RESULTS_2026-09-25_mpp_parity_top_mass.md`, PASS-SHARP) imposes criticality at k_tr = M̄_Pl on its tracked
quartics and declares the vacuum. Its open item (§2 "Open, not computed") is whether the same Planck-zero data, run
down, give the vacuum structure too. T2 asks: does **one** boundary principle, criticality at k_tr, give the
magnitudes (Test M) **and** the vacuum structure, namely
- the one-sided ν_R vacuum (X_R condensed, X_L empty: LR.2's condition),
- the SM orientation of the X_R condensate (rank one, stabiliser SU(3) × SU(2)_L × U(1)_Y),
- an up-type light doublet?

### 0.2 What is already known and not re-tested

- VA (`RESULTS_2026-09-24_planck_scale_tests.md`): along the frozen Q solution, the (4,1,2) quartics run from zero at
  k_tr to (α, β) = (−0.0363, +0.1391) at m_R, robustly misaligned (β > 0). The Majorana loop dominates β.
- J (`RESULTS_2026-09-24_adjoint_parity_tests.md`): the exchange of a heavy (1,1,3) triplet shifts
  (α, β) → (α + c_T/2, β − c_T), c_T = μ_T²/4m_T², and aligns the condensate for c_T > β (D1), with no upper edge in
  the full theory (triplet saturation, which needs λ_T > 0). The spectral-quartic threshold at A's point is
  β_L2 = 1.946967 (L2 = (α, β) = (−0.648989, 1.946967)).
- LR (same record, D6): with parity, one-sided wins over two-sided iff ρ + ρ′ > 2(α + β) − c_T (parallel colour
  vectors) and ρ > 2(α + β) − 2c_A − c_T (orthogonal), for product states.
- The doublet wall (`notes/missing_ingredients_2026-09-22/SYNTHESIS.md` §2.3): with spectral structure the
  Majorana-induced mass form is positive semidefinite on the up column, so the light doublet is down-type.

### 0.3 Rules

1. **Freezing.** Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker
   line).
2. **Files.** Scripts `scripts/dt2_*.py`, each checking this protocol's frozen-prefix hash at start-up; logs
   `results/dt2_*_runN_output.txt`, one per run, failed runs kept; records `results/dt2_*.json`.
3. **Imported code, unchanged, hashes checked at start-up, no `startup()` called:**
   - `scripts/pt_engine.py` (`726a5fa3…7777`);
   - `scripts/pl_common.py` (`d3e794ce…`), including its run-time rebinding `E.upper_start = pl_upper_start` (in
     force, as in Test M), and its general tensor functions `gauge_box`, `casimir_matrix`, `lam2`, `project`,
     `t4_from_forms`;
   - `scripts/jl_common.py` (`125ebbf0…`), including its run-time content swap `swap_content` (declared, as in
     Test M), and its vacuum machinery `params`, `vj`, `vlr`, `seeds_J`, `seeds_LR`, `local_min`, `classify_J`,
     `classify_LR`, `solve_point`, `quartic_min_on_sphere`, `t_scales`;
   - `scripts/mp_common.py` (`9b357228…`), for `CONTENTS`, `content_guess`, `q_at`/`fit` and `consistency`.
4. **Variants.** A variant not in §5 may be reported, but it cannot change a verdict.
5. **Reporting.** Every verdict states the numbers it rests on.
6. **Runtime.** CPython 3.12 (`…\codex-primary-runtime\dependencies\python\python.exe`), `PYTHONIOENCODING=utf-8`.

### 0.4 Inputs

- **Test M's central fit** (`results/mp_run.json`): content LRT, n* = 1.5583385836968282, M_t = 173.52765687717306 GeV,
  M_h = 125.2000 GeV, m_R = 4.4310 × 10¹³ GeV; at k_tr: g₄ = 0.471958, g_L = g_R = 0.521331, y_t = 0.371387,
  y_ν = 0.481452, f = 0.865177.
- The trajectory is recomputed by Test M's own code path (`mp_common.q_at` with content LRT at n = n*, `Mt_in` set to
  the recorded M_t) and must reproduce the record (control K-T2-0).
- Declared dimensionful inputs (not generated from zero by running): the X mass parameter m_X² = −1 (the unit of
  mass, as in J), the triplet mass m_T² = M² and cubic μ_T = 2M√c_T (so c_T = μ_T²/4m_T²), the X_L mass equal to the
  X_R mass (parity), no X_L†ΦX_R trilinear and no tr(TΦ†Φ) cubic (Test M's declared zeros), the colour adjoint
  absent (content LRT).

## 1. Model

### 1.1 Fields (46 real)

- Φ ∈ (1,2,2) complex, a 2 × 2 matrix, Φ → U_L Φ U_R†; its column 0 (the one that pairs with the ν_R direction of
  X_R below) is the up-type doublet h_u of Test M.
- X_R ∈ (4,1,2) complex, 4 × 2, X_R → U₄ X_R U_R†; the ν_R line is X_R = x e₄ e₀ᵀ (jl's `Xprod(3, 0)`).
- X_L ∈ (4,2,1) complex, 4 × 2, X_L → U₄ X_L U_L† (the same SU(4) weights as X_R: D6).
- T_R ∈ (1,1,3), T_L ∈ (1,3,1): real, T = Σ t_a σ_a/2, kinetic tr(∂T)².
- Canonical real coordinates: z = (x + iy)/√2 for every complex entry, t_a for the triplets.

### 1.2 The dimensionless quartic couplings (22; V₄ = Σ_k c_k I_k)

| group | invariants I_k |
|---|---|
| Φ (PQ-invariant) | (trΦ†Φ)², \|detΦ\|² |
| X_R | t_R² = (trX_R†X_R)², q_R = tr(X_R†X_R)² |
| X_L | t_L², q_L |
| triplets | (trT_R²)², (trT_L²)², trT_L² trT_R² |
| X_L–X_R | ρ: t_L t_R; ρ′: tr(X_L X_L† X_R X_R†) |
| X–T | t_R trT_R², t_L trT_L², t_R trT_L², t_L trT_R² |
| Φ–X | π1R: trΦ†Φ t_R; π2R: tr(Φ†Φ X_R†X_R); π1L: trΦ†Φ t_L; π2L: tr(ΦΦ† X_L†X_L) |
| Φ–T | trΦ†Φ trT_R², trΦ†Φ trT_L², tr(Φ T_R Φ† T_L) |

- This is the set of quartic invariants of PS × U(1)_X × U(1)_PQ, with U(1)_X the common X phase (J's Majorana number)
  and PQ acting on Φ alone. The relative X_L/X_R phase and PQ forbid det(X_L†X_R) (ρ″) and every PQ-odd Φ term; the
  gauge, Yukawa-leg and box structures below preserve these symmetries, so the running cannot generate them. Control
  K-T2-2 checks closure numerically: the full one-loop β tensor must lie in the span of the 22 invariants.
- Boundary condition: c_k = 0 at k_tr for all 22 (the prompt's rule, extending Test M's λ_h = λ_hs = λ_s = 0).

### 1.3 One-loop running (k_tr → m_R)

- **General formula** (engine header; Machacek–Vaughn), for real scalars with V = λ_abcd φ⁴/4!:
  16π² β_abcd = Λ²_abcd − 8κH_abcd + 3A_abcd + Λ^Y_abcd − 3Λ^S_abcd, κ = ½.
  - Λ² (scalar loops), 3A (gauge boxes), Λ^S (gauge legs) are computed exactly on explicit real generators of
    SU(4) × SU(2)_L × SU(2)_R on the 46 fields, with `pl_common.lam2`, `gauge_box`, `casimir_matrix`, and projected on
    the 22 invariant tensors with `pl_common.project`.
- **Yukawa terms: a declared rule** (Test M's reduced Yukawa set y_t, y_ν, f extended covariantly, as VA extended f):
  - legs (Λ^Y): per-field Y₂ = 3y_t² + y_ν² on all of Φ, f² on X_R, f_L² on X_L, 0 on the triplets;
  - boxes (−8κH): tr((Φ†Φ)²) gets −2(3y_t⁴ + y_ν⁴) (on the h_u line this is the engine's −6y_t⁴ − 2y_ν⁴ in β_λh);
    q_R gets −4f⁴ and q_L gets −4f_L⁴ (VA's Majorana ansatz M_N M_N† = f² X†X); π2R gets −8f²y_ν² and π2L gets
    −8f_L²y_ν² (on the (h_u, ν_R) line this is the engine's −4f²y_ν² in β_λhs, with c_π1R + c_π2R = 2λ_hs).
  - The (h_u, ν_R) line normalisations: λ_h = c_Φ1, λ_s = c_{t_R} + c_{q_R}, 2λ_hs = c_π1R + c_π2R.
- **The left-handed Majorana coupling (declared).** Test M adopts parity as exact (its §7), which requires the parity
  image f_L = f of the Majorana Yukawa on X_L. **Primary: f_L(μ) = f(μ)** in the quartic running. Its back-reaction on
  the running of y_ν and f is not in Test M's engine and is neglected (declared). **Recorded, not in the variation
  set:** Test M's literal truncation f_L = 0.
- **Couplings along the way:** g₄, g_L, g_R, y_t, y_ν, f from Test M's PS trajectory (`pt_engine.ps_state`), from k_tr
  down to the matching scale (= m_R in the central fit). ODE integration: `scipy.integrate.solve_ivp` (DOP853,
  rtol 10⁻¹⁰, atol 10⁻¹³).

## 2. What is measured at m_R

### 2.1 (i) One-sidedness: LR.2's condition with the running couplings

- λ₀ ≡ c_{t_R} + c_{q_R} (the ν_R-line quartic, α + β in J's notation; equal to the L side's under f_L = f), ρ, ρ′.
- The D6 conditions with triplet exchange of strength c_T: one-sided (product states) iff
  ρ + ρ′ > 2λ₀ − c_T and ρ > 2λ₀ − c_T (c_A = 0). At c_T = 0 this is "ρ > 2λ_eff" with λ_eff = λ₀.
- Reported: ρ, ρ′, λ₀, and the smallest c_T that satisfies both (c_T^{1s,D6}), against D1's effective-theory
  boundedness edge along the SM line, c_T < 2λ₀.

### 2.2 (ii) The SM orientation with the radiative quartics (jl_common's machinery)

- **Potentials.** jl's V_LR (37 variables; L and R sides, triplets, cross terms) and V_J (20 variables; R side only)
  with J's parameter map: α = c_{t_R}, β = c_{q_R}, λ_T = c_{T_R}, κ_T = c_{t_R T_R}, ρ = c_ρ, ρ′ = c_ρ′, ρ″ = 0,
  λ_TT = c_{TT}, κ_T× = c_{t_R T_L} (= c_{t_L T_R} by parity); m_X² = −1; m_T² = M²; μ_T = 2M√c_T; the colour adjoint
  decoupled exactly as in J.2(a) at c_A = 0 (m_A² = M², μ_A = 0, a₃ = 0, λ_A1 = 0.5, λ_A2 = 0, its portals 0).
- **Scan.** c_T/λ₀ ∈ {0, 0.05, 0.10, …, 4.00} (81 points), at M² = 64 (J's decisive value); 16 random starts plus
  jl's structured seeds per point.
- **Boundedness first.** The quartic part is tested with `quartic_min_on_sphere` (16 starts, as J/LR) for V_J and
  V_LR at each c_T (the quartic part does not depend on c_T, so once per potential suffices; it is repeated at three
  c_T values as a check).
- **Vacuum criteria.**
  - *Primary (the prompt's):* the SM orbit is the **global** minimum of the tree potential at m_R. If the quartic part
    is unbounded below, no global minimum exists, and the SM orbit is not the global minimum for any c_T.
  - *Secondary (recorded; cannot change a label):* the **m_R-scale vacuum**, the lowest local minimum among those
    reached from jl's seeds and the random starts that stay within |z|_∞ ≤ 30 √(max(t_scales)) + 30 and have
    V > −10⁶; starts that leave that region are counted as runaways. With a bounded potential the two criteria agree;
    control K-T2-5 checks that the filtered minimiser reproduces `solve_point` at bounded points.
- **Classification:** `classify_LR` for V_LR (SM = one-sided, rank one, stabiliser 12, the empty side's triplet
  zero), `classify_J` for V_J.
- **Reported:** c_T,min(J) and c_T,min(LR) = the smallest grid c_T with an SM vacuum (non-ambiguous), and whether SM
  persists on the rest of the grid; compared with D1's threshold c_T > β (β = c_{q_R}(m_R)) and with the natural
  threshold c_nat below.

### 2.3 (iii) Which doublet is lighter

- At the ν_R vacuum X_R = x e₄e₀ᵀ, the Φ–X_R portals give the columns of Φ the mass² shifts
  δm²(column 0 = h_u) = (c_π1R + c_π2R)|x|² and δm²(column 1 = h_d) = c_π1R |x|², so
  m²(h_u) − m²(h_d) = c_π2R |x|² at equal bare mass (a single bidoublet has one PS-invariant mass term m_Φ² trΦ†Φ; the
  PQ-breaking mixing is a declared small input and does not change the ordering of the diagonal entries).
- **UP-LIGHT** iff c_π2R(m_R) < 0; **DOWN-LIGHT** iff c_π2R(m_R) > 0.

## 3. Decision rules

- **c_nat** = β_L2/10 = 0.1946967 (one tenth of J's spectral-quartic threshold, the prompt's example, fixed here).
- On the central trajectory at M² = 64 with f_L = f, primary criterion:
  - **ALIGNED-NATURAL:** the SM orbit is the one-sided global minimum of V_LR for some c_T ≤ c_nat.
  - **ALIGNED-TUNED:** as above, but only for c_T > c_nat.
  - **MISALIGNED:** no c_T on the grid gives the one-sided SM orbit as the global minimum (this includes an unbounded
    quartic potential), or the SM orbit arises only two-sided.
  - **UNDETERMINED:** the central label differs from the label in any variant of §5.
- **The doublet label** UP-LIGHT or DOWN-LIGHT (§2.3), and it must be the same in every variant of §5 to count;
  otherwise UNDETERMINED.
- **The T2 reading.** One boundary principle supplies the vacuum structure iff ALIGNED-* and UP-LIGHT.

## 4. Controls (all must pass before a verdict counts)

- **K-T2-0.** Hashes (prefix; engine; `pl_common`; `jl_common`; `mp_common`). Test M's central point is reproduced:
  M_t and M_h within 10⁻⁴ GeV of the record, and y(k_tr), y(m_R) within 10⁻⁶ relative.
- **K-T2-1.** The explicit machinery reproduces, on the lines:
  - VA's (4,1,2) coefficients: boxes α: (0.84375, 3.375, 1.125), β: (2.25, −2.25, 0) in (g₄⁴, g₄²g_R², g_R⁴); scalar
    loops α: (48, 48, 12), β: (0, 24, 24); Casimir 12C₂ with C₂ = 1.875g₄² + 0.75g_R²;
  - the engine's boxes: λ_s (99/32, 9/8, 9/8) (= c_{t_R} + c_{q_R}), λ_hs: 9/8 g_R⁴ (= (c_π1R + c_π2R)/2), λ_h:
    (3/8)[2g_L⁴ + 2g_R⁴ + (g_L² + g_R²)²] (= c_Φ1), and C₂(h) = (3/4)(g_L² + g_R²);
  - to 10⁻¹⁰.
- **K-T2-2.** Closure: at three random coupling points (random c_k, gauge and Yukawa values), the full β tensor lies in
  the span of the 22 invariants (relative residual below 10⁻¹⁰).
- **K-T2-3.** Restricted to the X_R couplings (the others held at zero), the running along the frozen Q central
  solution reproduces VA-Q's (α, β)(m_R) = (−0.036282, +0.139140) to 10⁻⁶.
- **K-T2-4.** At k_tr the running's β(c_Φ1) equals the engine's β_λh at zero quartics (Test M's MPP condition, zero to
  10⁻¹⁰ in units of the box).
- **K-T2-5.** At three bounded parameter points (J's L1 lock with c_T in its window), the filtered minimiser returns
  the same class and energy as `jl_common.solve_point`.

## 5. Variation set

| variant | change |
|---|---|
| V1a, V1b | Test M's W1a and W1b fits (k_tr = M̄_Pl/10 and 10 M̄_Pl, their own n*): the trajectories are recomputed the same way and the 22 couplings rerun from zero at their k_tr |
| V2a, V2b | M² = 16 and 256 in the scans of §2.2 (central trajectory) |

Recorded, not in the variation set: f_L = 0 (Test M's literal truncation): the running is repeated and the
boundedness of the X_L quartic (α_L + β_L, α_L + β_L/2) is reported; and a *stabilised* scan in which the triplet
self-coupling and the X–T portals are replaced by J's declared values (λ_T = 0.5, κ_T = κ_T× = λ_TT = 0), keeping the
radiative (α, β, ρ, ρ′), which isolates the orientation and one-sidedness questions from the triplet's boundedness.

## 6. Stated priors (before any T2 computation)

Drafting estimates (not computed): every one-loop gauge box is positive semidefinite along every field direction, so
from zero at k_tr each quartic direction without a Yukawa coupling comes out negative at m_R. The triplets have no
Yukawa coupling, so λ_T(m_R) < 0 is expected. The cross terms ρ, ρ′ come only from the SU(4) box (no Yukawa box links
X_L and X_R), so they should be small, of order −10⁻², against 2λ₀ ≈ 0.3. The SU(2)_R box is proportional to the
identity on the two doublet-type fields, so it feeds π1R only; π2R comes only from the Majorana–Dirac box and should be
positive (down-type light), the doublet wall again.

| item | prior |
|---|---|
| controls pass | 85 % |
| λ_T(m_R) < 0 (triplet direction unbounded) | 90 % |
| ρ(m_R) < 0 | 75 % |
| DOWN-LIGHT | 90 % |
| label: MISALIGNED | 85 % |
| label: ALIGNED-TUNED | 6 % |
| label: ALIGNED-NATURAL | 3 % |
| label: UNDETERMINED | 6 % |
| secondary (m_R-scale vacuum): a one-sided SM vacuum for some c_T | 40 % |

## 7. What the outcomes mean

- **ALIGNED-* and UP-LIGHT:** Planck criticality supplies the magnitudes and the vacuum structure; the triplet is
  then a natural (or tuned) part of the vacuum sector.
- **MISALIGNED or DOWN-LIGHT:** the boundary principle that fixes the magnitudes does not fix the vacuum structure;
  the vacuum stays declared (option (a)), and the triplet sector needs its own boundary data. The recorded stabilised
  scan says whether it would work if the triplet sector were given such data.

(Results follow below; nothing above this line was edited after the run.)


## Results (appended 25 September 2026, after the run)

### Files, hashes and deviations

- **Scripts:** `scripts/dt2_run.py` (the driver) and `scripts/dt2_quartics.py` (the 46-field one-loop machinery), with
  the start-up module `scripts/dt_common.py`.
- **Log:** `results/dt2_run_run1_output.txt` (one run, 2343 s). **Record:** `results/dt2_run.json`.
- **Hashes.** The run checks the frozen prefix (`d8e337c4…b0db6`) and the four engines, all PASS: `pt_engine` 726a5fa3…,
  `pl_common` d3e794ce…, `jl_common` 125ebbf0…, `mp_common` 9b357228…. `dt2_quartics.py` is `fcc2e27f…9b859`; T4
  imports it with that hash.
- **Deviation (bookkeeping only).** `dt_common.py` gained the entries of later protocols during the session, so its
  hash in the log (4b29ba9b…) is not today's. The T2 code path did not change.
- **Otherwise as frozen:**
  - the 81-point grid in c_T/λ₀, with 16 random starts plus jl's structured seeds per point;
  - the boundedness test repeated at c_T/λ₀ ∈ {0, 1, 3};
  - the runaway filter of §2.2;
  - the variants of §5 and the two recorded runs.

### Controls (all pass)

| control | result |
|---|---|
| tensors | the 22 invariant polynomials reproduced to 1.4 × 10⁻¹⁵; gauge invariance of the invariant tensors 3 × 10⁻¹⁷; projection residuals 3 × 10⁻¹⁶ |
| K-T2-0 | Test M's central point: M_t = 173.527657 GeV and M_h = 125.200003 GeV, as recorded; y(k_tr) and y(m_R) agree to 2 × 10⁻⁸ and 8 × 10⁻⁸ relative |
| K-T2-1 | every VA and engine coefficient of §4 reproduced (largest deviation 2 × 10⁻¹⁴); the SU(2)_R box feeds π2R with exactly zero |
| K-T2-2 | closure residuals ≤ 6 × 10⁻¹⁵ at three random points; fast against full β ≤ 3 × 10⁻¹⁴ |
| K-T2-3 | VA-Q's (α, β)(m_R) = (−0.036282191, +0.139140079) reproduced to 1.3 × 10⁻¹³ |
| K-T2-4 | β(c_Φ1) at k_tr = 1.7 × 10⁻¹⁶ (7.5 × 10⁻¹⁶ of the box) |
| K-T2-5 | the filtered minimiser returns solve_point's class and energy at c_T = 0.15, 0.17, 0.19, for J and LR |

### The quartics at m_R (central: f_L = f, from zero at k_tr = M̄_Pl over 10.91 e-folds)

| coupling | value at m_R = 4.431 × 10¹³ GeV |
|---|---|
| α = c_tR, β = c_qR | −0.037819, +0.186835 (λ₀ = α + β = 0.149015) |
| the X_L pair (f_L = f) | equal to the X_R pair |
| ρ, ρ′ | −0.008747, −0.025506 |
| λ_T (both triplets), λ_TT | −0.087870, −2.8 × 10⁻⁴ |
| κ_T (t_R trT_R²), κ_T× | −0.038718, +1.3 × 10⁻⁴ |
| c_Φ1, c_Φ2 | +0.004729, −0.079179 |
| c_π1R, c_π2R | −0.013850, +0.125618 |
| Φ–triplet portals | −0.038509 (each doublet–triplet), 0 (tr(ΦT_RΦ†T_L)) |

Two recorded side findings:
- **Test M's tracked quartics shift in the full running.** Its three tracked quartics in the full 22-coupling running
  are λ_h = 0.004729, λ_hs = 0.055884 and λ_s = 0.149015. The engine's truncated running gives 0.006905, 0.058649 and
  0.158549. The Schur complement λ_h − λ_hs²/λ_s moves from −0.014790 to −0.016229.
  - The shift comes from the loops of the fields and couplings that Test M's engine does not track: X_L, the
    triplets, the second doublet column, and the untracked portals.
  - T4 includes it in its matching (K-T4-1 reproduces −0.0162288).
- **The bidoublet quartic is negative along the equal-VEV direction:** 4c_Φ1 + c_Φ2 = −0.0603.

### Verdicts under the frozen rules

| item | label | numbers it rests on |
|---|---|---|
| **(ii) orientation and one-sidedness (primary: global minimum)** | **MISALIGNED**, in the central run and in all four variants | the quartic part of V_J and of V_LR is unbounded below at every c_T. The smallest value of V₄ on the unit sphere is −0.3515 = 4λ_T (central, identical at c_T/λ₀ = 0, 1, 3), −0.2623 (V1a) and −0.4524 (V1b). So no global minimum exists |
| **(i) one-sidedness (D6)** | impossible inside the EFT window | one-sidedness needs c_T > 2λ₀ − ρ − ρ′ = 0.3323 and c_T > 2λ₀ − ρ = 0.3068. The EFT boundedness edge (D1) is c_T < 2λ₀ = 0.2980 |
| **(iii) doublet** | **DOWN-LIGHT**, in the central run, V1a and V1b | c_π2R = +0.1256, +0.0743 and +0.1832 respectively |
| **T2 reading** | **THE VACUUM STRUCTURE IS NOT SUPPLIED** | MISALIGNED and DOWN-LIGHT |

| variant | λ₀ | β | ρ, ρ′ | D6 needs c_T > | edge 2λ₀ | c_π2R | λ_T | min V₄ |
|---|---|---|---|---|---|---|---|---|
| central (M² = 64; V2a, V2b differ only in M²) | 0.1490 | 0.1868 | −0.0087, −0.0255 | 0.3323 | 0.2980 | +0.1256 | −0.0879 | −0.3515 |
| V1a (k_tr = M̄_Pl/10, its own n*) | 0.0655 | 0.0932 | −0.0080, −0.0219 | 0.1610 | 0.1311 | +0.0743 | −0.0656 | −0.2623 |
| V1b (k_tr = 10 M̄_Pl) | 0.2565 | 0.3158 | −0.0085, −0.0273 | 0.5489 | 0.5131 | +0.1832 | −0.1131 | −0.4524 |

### Why each failure is a sign, not a number

- **The mechanism.** From zero at k_tr, the leading-log value at m_R is c ≈ −β(k_tr) ln(k_tr/m_R). At k_tr, β contains
  only the gauge boxes (positive semidefinite along every direction) and the Yukawa boxes (negative). The full running
  keeps each of the three signs below, in every variant.
- **λ_T < 0.** No Yukawa couples to the triplets, so only gauge boxes feed λ_T, and it comes out negative. The tree
  potential is unbounded along the triplets for any Planck-zero boundary condition.
- **ρ, ρ′ < 0.** No fermion couples to both X_L and X_R at one loop, so only the SU(4) box feeds them. The D6
  conditions need ρ > 2λ₀ − c_T > 0 inside the window c_T < 2λ₀, which a negative ρ never meets. One-sidedness is
  therefore impossible inside the EFT window for any Planck-zero boundary condition.
- **π2R > 0.** The SU(2)_R box feeds π1R only (K-T2-1), and the Majorana–Dirac box (−8f²y_ν² in β) is the only source
  of π2R. So π2R > 0: the Φ column paired with the ν_R direction (h_u) is the heavier, which is the doublet wall of the
  spectral analysis (`SYNTHESIS.md` §2.3), now produced by the running.

### (ii) The m_R-scale vacuum (secondary; recorded; cannot change a label)

The tree bounce estimate along the triplet direction is S ≈ 8π²/(3|λ_T|) = 300 in the central run (401 in V1a, 233 in
V1b). A local minimum at the m_R scale would therefore be long-lived, so the lowest local minimum reached within the
filter region is a meaningful secondary. Its classes (SM, SPREAD = rank two, TWO-SIDED) along c_T/λ₀:

| scan | J (R side only): SM rows | LR (both sides) |
|---|---|---|
| central, M² = 64 | 11/81: c_T/λ₀ ∈ [1.25, 1.75] (c_T = 0.186–0.261); spread elsewhere | two-sided up to 1.65; **one-sided SM at 1.70 and 1.75** (c_T = 0.2533, 0.2608); spread (one-sided, rank two) from 1.80 |
| central, M² = 16 (V2a) | 5/81: [1.25, 1.45] | two-sided up to 1.40; SM at 1.45 (c_T = 0.216); spread from 1.50 |
| central, M² = 256 (V2b) | 12/81: [1.30, 1.85] | two-sided up to 1.80; SM at 1.85 (c_T = 0.276); spread from 1.90 |
| V1a, M² = 64 | 5/81, from c_T = 0.0950 | SM at 2/81, from c_T = 0.1049 (1.6λ₀) |
| V1b, M² = 64 | 11/81, from c_T = 0.3207 | no SM row: two-sided, then spread |
| **stabilised** (λ_T = 0.5, κ_T = κ_T× = λ_TT = 0), M² = 64 | **55/81: SM for every c_T/λ₀ ≥ 1.30 (c_T ≥ 0.1937), up to 4** | **two-sided at all 81 points** |

Runaway starts: 2063 (central, M² = 64), 2676 (M² = 16), 1884 (M² = 256), 2167 (V1a), 2110 (V1b), 0 (stabilised).

- **The secondary labels.** ALIGNED-TUNED at the central point (c_T,min(LR) = 0.2533 > c_nat = 0.1947). MISALIGNED for
  the stabilised scan and for V1b.
- **The one-sided SM rows come from the unbounded direction.** They exist only where the triplet direction is
  unbounded, in a sliver of one or two grid points just before the vacuum turns rank two. With the stabilised triplet
  the LR vacuum is two-sided at every c_T, as D6 requires. So the secondary ALIGNED-TUNED belongs to the unstable
  direction, not to the vacuum sector.
- **Orientation alone.** J's question, on the R side only, needs c_T > β.
  - Here β = 0.1868 is the radiative Majorana-box value, so J's SM rows start at 1.25–1.30λ₀ = 0.186–0.194.
  - With the stabilised triplet the SM orbit then persists up to c_T = 4λ₀, with no upper edge, as J found.
  - This threshold is 0.96–0.99 c_nat, because the radiative β is about one tenth of the spectral β_L2. By the
    prompt's measure, orientation alone would sit at the edge of natural. **One-sidedness is what fails.**

### Recorded: f_L = 0 (Test M's literal truncation)

- With no Majorana box on X_L, q_L runs only to +0.0009. The X_L quartic is then negative along both X_L directions:
  (α_L + β_L, α_L + β_L/2) = (−0.03844, −0.03891). The potential is unbounded along X_L as well as along the
  triplets.
- The R side and the doublet hardly move: λ₀ = 0.149009, c_π2R = +0.1256 (DOWN-LIGHT). ρ, ρ′ = −0.0100, −0.0277, and
  D6 needs c_T > 0.3357.
- Parity (f_L = f) is therefore what keeps the X_L direction bounded; Test M's truncation f_L = 0 would leave it
  unbounded.

### What the outcome means (§7)

- **Magnitudes, not structure.** The boundary principle that fixes the magnitudes (Test M) does not fix the vacuum
  structure. The vacuum stays declared (option (a)).
- **Three signs, not numbers.** The three failures are signs set by which one-loop boxes exist:
  - gauge boxes alone on the triplets;
  - the SU(4) box alone between X_L and X_R;
  - the Majorana–Dirac box alone on π2R.

  They do not depend on k_tr, n or the gauge couplings, and V1a and V1b confirm this.
- **The stabilised scan.** It answers §7's question: suppose the triplet sector were given its own boundary data
  (λ_T > 0).
  - The orientation would then come out at c_T ≈ β_rad, at about c_nat.
  - One-sidedness would still fail. It needs an X_L–X_R cross coupling larger than 2λ₀ − c_T > 0, which no
    boundary-zero running produces.
- **What is still missing.** The triplet sector and the X_L–X_R sector each need boundary data of their own, and so
  does the doublet ordering.
  - With the declared equal X_L and X_R masses (parity), one-sidedness is a question for the quartics, which cannot
    answer it from zero.
  - A mass splitting (for example D-parity broken above m_R) would settle it by input, which is option (a) again.

### Stated priors against outcomes

| item | prior | outcome |
|---|---|---|
| controls pass | 85 % | yes |
| λ_T(m_R) < 0 | 90 % | yes (−0.0879) |
| ρ(m_R) < 0 | 75 % | yes (−0.0087) |
| DOWN-LIGHT | 90 % | yes (c_π2R = +0.1256) |
| label MISALIGNED | 85 % | **yes** |
| label ALIGNED-TUNED | 6 % | no |
| label ALIGNED-NATURAL | 3 % | no |
| label UNDETERMINED | 6 % | no |
| secondary: a one-sided SM vacuum for some c_T | 40 % | yes, at 2 of 81 points (c_T = 0.253, 0.261), and only with the unbounded triplet |

The drafting estimates of §6 held: ρ and ρ′ are of order −10⁻² against 2λ₀ ≈ 0.3, and π2R is positive, from the
Majorana–Dirac box only.
