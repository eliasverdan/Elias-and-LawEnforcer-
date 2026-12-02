# The (k_tr, n) map of the Planck-boundary route: what a principle has to fix — frozen protocol (27 September 2026)

*Written for item 3b.1 of the 27 Sep dynamics-sources discussion, and frozen at creation, before any computation of
this protocol. It uses Test M's engine unchanged and some of Test M's and T4's recorded numbers as declared inputs
(§0.4). Everything above the marker line at the end of this protocol is frozen. Results are appended below it.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **Test M** (`RESULTS_2026-09-25_mpp_parity_top_mass.md`) imposes the multiple-point conditions at a transition
  scale k_tr: λ_h = λ_hs = λ_s = 0 and β_λh = 0 at k_tr. It uses left–right parity, content LRT, the Dirac ratio
  n = y_ν²/y_t² at m_R, and the seesaw target m_ν3 = 0.050 eV.
  - With n fitted to M_h = 125.20 GeV at k_tr = M̄_Pl it gave M_t = 173.53 GeV: PASS-SHARP, within its bound of
    1.30 GeV.
  - T4 moved k_tr to M_Pl and improved the thresholds. It got 174.24 GeV: FAIL. The shift came from k_tr.
- **Two inputs of the route are fixed by nothing in the construction: k_tr and n.** The route predicts only if a
  principle fixes them.
- **This protocol maps the (k_tr, n) plane with Test M's engine to state two things:**
  1. where the pair (M_h, M_t) is reproduced;
  2. how precisely a principle has to fix k_tr, n, or both.
- It tests no principle. The scales listed in §1.5 are located on the map as records, not as candidates.

### 0.2 Rules

1. **Freezing** as for the earlier protocols: the sha256 of the prefix up to and including the marker line is
   recorded at the first run and checked by every script.
2. **Files.**
   - Scripts `scripts/pbm_*.py`, each checking this prefix hash.
   - Logs `results/pbm_*_runN_output.txt`, one per run, with failed runs kept.
   - Records `results/pbm_*.json`.
3. **Imported code, unchanged, hashes checked:**
   - `pt_engine.py` (726a5fa3…)
   - `pl_common.py` (d3e794ce…)
   - `jl_common.py` (125ebbf0…)
   - `mp_common.py` (9b357228…)

   Two run-time substitutions are in force, as in Test M:
   - `pl_common`'s rebinding of `pt_engine.upper_start`;
   - `jl_common.swap_content`.

   None of these modules' `startup()` is called. No other rebinding is made.
4. **Deviations** from this protocol are recorded in the results, with the reason. Outputs outside §1 may be reported
   but change no label.
5. **Runtime.** The Codex CPython 3.12 runtime with `scripts/_deps`, as for Test M.

### 0.3 The solve at a point (Test M's, unchanged)

- **A point (k, n)** is `mp_common.q_at(n, dict(k_tr=k, …), state, fallback)` inside
  `jl_common.swap_content(mp_common.CONTENTS[content])`.
  - That is `pl_common.solve_Q`: Q's six conditions in the six unknowns, with M_t self-consistency.
  - The six conditions are:
    - the three SM gauge couplings at M_t;
    - β_λh(k_tr) = 0;
    - n(m_R) = n;
    - m_ν3^min = 0.050 eV.
  - It returns M_h and M_t.
- **Consistency at a point** is `mp_common.consistency`, Test M's (a)–(d) unchanged:
  - (a) solved, with f ∈ (0, √4π) at k_tr and where f is defined;
  - (b) perturbative;
  - (c) λ_h ≥ 0 on [m_R, k_tr);
  - (d) λ_s > 0 where the singlet is removed.
- **The fit n\*(k).** The target is M_h(n\*) = 125.20 GeV.
  - Secant iteration from a starting n₀, with n₁ = n₀ − 0.02, to |M_h − 125.20| < 10⁻⁴ GeV.
  - If that fails, Test M's rule with the caller's continuation state:
    1. the bracket (1.30, 1.65), widened by 0.15 up to six times;
    2. then the grid n = 0.25, 0.50, …, 4.0;
    3. brentq with xtol 10⁻⁶.
- **Continuation.**
  - Each solve starts from the stored solution (u, M_t) of the nearest point already solved.
  - The fallback is Test M's starting guess, `mp_common.content_guess(content)`.

### 0.4 Declared inputs (read from records completed before this protocol)

- **Targets** (engine `INPUTS`): M_h = 125.20 GeV (σ 0.11), M_t = 172.57 GeV (σ 0.29).
- **Test M** (`results/mp_run.json`), at k_tr = M̄_Pl = 2.435 × 10¹⁸ GeV:
  - n\* = 1.5583386, M_t = 173.527657 GeV;
  - W1a (k_tr/10): n\* 1.4305, M_t 172.942;
  - W1b (10 k_tr): n\* 1.6412, M_t 174.249;
  - S1 scan, M_h(n) for n = 1.00, 1.25, 1.50, 1.75, 2.00: 143.085, 135.426, 127.149, 118.861, 110.896 GeV;
  - fitted scales Λ = 9.766 × 10¹⁴ GeV and m_R = 4.431 × 10¹³ GeV.
- **Test M's largest consistent shift that does not move k_tr:** Δ′ = 0.381 GeV (W6a/W6b, α_s ± 0.0009). W8 is
  0.312 and the others are ≤ 0.113.
- **T4.C** (Test M's model and matching at k_tr = M_Pl = 1.2209 × 10¹⁹ GeV): n\* = 1.620797, M_t = 174.0194 GeV.

## 1. What is computed

### 1.1 C1, the fitted curve (primary)

- **Grid.** log₁₀(k_tr/GeV) ∈ {15.00, 15.25, …, 19.50} (19 values), content LRT.
- **Lower end of the domain.** The engine needs k_tr > Λ: `pt_engine.ps_state` raises for a scale above the start
  of the downward run, and the diagnostics read the couplings at Λ.
  - Test M's Λ is 10^14.99 GeV, so the domain starts just above it.
  - A point with k_tr ≤ Λ_fit cannot be solved and is recorded as such.
- **At each k:** n\*(k), M_t, m_R, Λ, the couplings at k_tr, and consistency (a)–(d).
- **Order.**
  1. Start from Test M's central fit, reproduced at M̄_Pl (control K2).
  2. Descend through 18.25, 18.00, …, 15.00, each fit starting at the previous n\* and solution.
  3. Then ascend through 18.50, …, 19.50 from the M̄_Pl solution.
- **A failed fit** is recorded, and the sweep continues from the last successful solution.

### 1.2 C2, the plane (primary)

- **Grid.** The 19 values of k, and n ∈ {1.00, 1.10, …, 2.00} (11 values), content LRT.
- **At each point:** M_h, M_t and consistency.
- **Continuation.** Each row starts from C1's solution at that k and steps outward in n in both directions. An
  unsolved point is recorded and does not stop the row.

### 1.3 C3, the crossing and its Jacobian (primary)

- **The crossing point (k_c, n_c).** Here M_h = 125.20 and M_t = 172.57 GeV.
  - Start from linear interpolation of C1's M_t in log₁₀ k between consistent neighbours.
  - Refine by secant iteration on log₁₀ k, each step a C1 fit, to |M_t − 172.57| < 0.005 GeV (at most 8 steps).
  - If C1 has no consistent bracket of 172.57, C3 is not run, and that is recorded.
- **The Jacobian** J = ∂(M_h, M_t)/∂(log₁₀ k_tr, n) at (k_c, n_c).
  - Central differences with steps 0.05 in log₁₀ k and 0.01 in n.
  - Four solves at fixed (k, n) around the point.

### 1.4 C4, the engine's own spread at the crossing (recorded)

- **Variants.** Test M's consistent variants that do not move k_tr, with Test M's definitions (`mp_run.py`'s list):
  W2, W5, W6a, W6b, W7a, W7b, W8 (LRT); W10 (LR0); W11 (LR). All are taken at k_tr = k_c.
- **For each variant:**
  - (i) M_h and M_t at fixed (k_c, n_c). These give the fixed-point shifts δM_h and δM_t.
  - (ii) The refitted n\* and M_t. This gives the shift of the prediction, as in Test M.
- **Starting points.** The LRT variants start from the (k_c, n_c) solution. W10 and W11 start from
  `content_guess`, as in Test M.
- **Recorded:** Δ′_t(k_c), the largest |shift (ii)|, and Δ′_h(k_c), Δ′_t,fix(k_c), the largest |δ| of (i), all over
  consistent variants. They do not change the windows of §1.5, which use the declared Δ′.

### 1.5 Definitions: windows, regions, tolerances, located scales

- **Windows on the fitted curve** (M_h exact; only consistent C1 points; linear interpolation of M_t in log₁₀ k):
  - W_exp = {k : |M_t − 172.57| ≤ 0.58 GeV} (2σ, experimental only; Test M's rule with Δ_th = 0);
  - W_th = {k : |M_t − 172.57| ≤ 0.58 + Δ′ = 0.961 GeV}.
  - A window is the set of intervals of consecutive consistent grid points on which the condition holds, with
    interpolated edges.
  - An edge set by the domain boundary (15.00 or 19.50), by an unsolved point or by an inconsistent point is
    reported as such, and the width is then a lower bound.
- **The joint region** R_exp = {(k, n) : |M_h − 125.20| ≤ 0.22, |M_t − 172.57| ≤ 0.58} (2σ each). It is computed two
  ways:
  1. **linearised at the crossing:** the parallelogram J⁻¹([−0.22, 0.22] × [−0.58, 0.58]);
  2. **from C2 (recorded):** by bilinear interpolation on the grid, as a check of the linearisation.
- **Tolerances a principle must meet** (the outputs of this protocol):
  - **T-k.** The principle fixes k_tr only, and n is fitted to M_h. Then k_tr must lie in W_exp (W_th). The widths
    are reported in decades and in e-folds.
  - **T-n.** The principle fixes n only, and k_tr is fitted to M_h. Then n must lie in n\*(W_exp), the image of the
    window under C1's n\*(k). This is reported as an interval of n.
  - **T-kn.** The principle fixes both. Then (k, n) must lie in R_exp.
    - Reported: R_exp's widths along its two edge directions, i.e. the tolerance on the combination that M_h fixes
      and on the one that M_t fixes.
    - Also reported: its extents in log₁₀ k and in n, and the n-width at fixed k.
- **Located scales**, each inside W_exp? inside W_th? (records, not evidence for the scale):
  - Λ_fit, the fit's own unification scale (Λ at the lowest consistent C1 point). It lies at or below the domain's
    lower end, so it is located by linear extrapolation of M_t in log₁₀ k from the two lowest consistent C1 points,
    recorded as an extrapolation;
  - M̄_Pl = 2.435 × 10¹⁸ GeV;
  - M_Pl = 1.2209 × 10¹⁹ GeV;
  - T4's band √g\* M_Pl, g\* ∈ [0.3, 1.5].
- **C5, the composite content (recorded secondary).** C1 repeated for Test M's sibling (content composite, no parity
  partners) on the same k grid, starting from `content_guess('composite')` at M̄_Pl. It reports W_exp for that
  content. It changes no label.

## 2. Controls

- **K1.** The prefix hash and the four engine hashes. Every script's own source sha256 is printed.
- **K2.** C1's fit at k_tr = M̄_Pl reproduces Test M's central fit: n\* to 10⁻⁵ and M_t to 10⁻³ GeV.
- **K3.** Fits at M̄_Pl/10 and 10 M̄_Pl reproduce Test M's W1a and W1b: n\* to 10⁻³ and M_t to 10⁻² GeV. The
  continuation start differs from Test M's, hence the looser tolerance.
- **K4.** A fit at M_Pl reproduces T4.C: n\* to 10⁻³ and M_t to 10⁻² GeV.
- **K5.** Solves at M̄_Pl and n = 1.00, 1.25, 1.50, 1.75, 2.00 reproduce Test M's S1 M_h values to 10⁻² GeV.
- **Failure rule.** If K2–K5 fail, the map is not reported as Test M's engine, and every label is INCONCLUSIVE
  (engine not reproduced).

## 3. Labels (the map's outcome)

- **TARGET.** W_exp contains at least one interval of consistent points with both edges interior, i.e. set by the
  M_t condition.
- **TARGET (edge-limited).** W_exp is non-empty, but some edge is set by the domain boundary, an unsolved point or a
  consistency failure.
- **NO TARGET.** No consistent C1 point has |M_t − 172.57| ≤ 0.58 GeV. The route cannot fit (M_h, M_t) at 2σ with
  this engine for any k_tr in the domain; W_th is reported.
- **INCONCLUSIVE.** A control fails, or more than 4 of the 19 C1 points are unsolved.
- The label is reported together with T-k, T-n, T-kn and the located scales.

## 4. Stated priors (before any computation of this protocol)

- **The fitted curve.**
  - M_t rises monotonically with k_tr along C1. Test M's W1 gives about 0.59 GeV per decade below M̄_Pl and 0.72
    above, so the slope grows with k.
  - n\* rises with k: 1.43 at M̄_Pl/10 and 1.64 at 10 M̄_Pl.
- **The crossing** is at log₁₀ k_c ≈ 16.7 ± 0.4, with n_c ≈ 1.34 ± 0.05.
- **The windows.**
  - W_exp ≈ [15.5, 17.7]. The lower edge may be set by the domain boundary, i.e. the window is edge-limited.
  - M̄_Pl and M_Pl lie outside W_exp.
  - M̄_Pl sits at the edge of W_th: Test M's 173.528 against the edge 173.531.
- **The Jacobian at the crossing.** Estimated from S1 and W1: J ≈ [[+4.3, −33], [+2.3, −13.4]] (GeV per decade, GeV
  per unit n).
  - At fixed n, M_h pins log₁₀ k to about ±0.05. At fixed k, it pins n to about ±0.007.
  - Along the M_h-curve, M_t allows about ±1 decade.
- **Consistency** holds over [15.5, 19.5]. Near Λ it is unknown.
- **Label probabilities:** TARGET 45%, TARGET (edge-limited) 40%, NO TARGET 10%, INCONCLUSIVE 5%.

## 5. What each outcome means (stated in advance)

- **TARGET or TARGET (edge-limited).**
  - The route's remaining freedom becomes a concrete target. A principle for the transition scale must put k_tr in
    W_exp.
  - **If both Planck values lie outside W_exp,** multiple-point criticality with parity needs its boundary one or
    more decades below the scale where G k² ~ 1. Then the gravitational reading of the boundary ("gravity supplies
    the Planck data") is disfavoured by the engine. The natural next zero-parameter candidate becomes a
    unification-scale boundary, i.e. criticality at or near Λ (item 3b.2).
  - **T-kn quantifies what a two-parameter principle must achieve.**
    - Estimate from §4: the combination fixed by M_h, roughly n − 0.13 log₁₀ k, must be right to about 0.5 %.
    - The other combination is loose.
- **NO TARGET.** The multiple-point-plus-parity route cannot reproduce both masses at any transition scale in the
  domain with this engine. Only engine improvements (thresholds, matching) could reopen it.
- **In every case** the map is a statement about the engine as it stands, with T4's threshold improvement as a known
  k-dependent systematic (+0.04 GeV at M̄_Pl, +0.22 GeV at M_Pl). It is not a test of any principle.

(Results follow below; nothing above this line was edited after the run.)

## Results (27 September 2026)

**Label under the frozen rules: TARGET (edge-limited).**
- All controls pass. 4 of the 19 C1 points have no fit, which respects the cap of 4.
- The window W_exp = [10^16.25, 10^17.77] GeV. Its lower edge is set by the grid point below it, which has no fit. Its upper
  edge is set by the M_t condition.
- A finer resolution (recorded, §E below) puts the lower edge at 10^16.12 GeV. There it too is set by the M_t
  condition, just above the fold at 10^16.10 where the fitted curve ends.
- **Neither Planck value lies in W_exp.**
- **M_t never reaches its central value** anywhere on the fitted curve. Its minimum is 172.66 GeV, near 10^16.57 GeV.

### Files, hashes, runs

- **Protocol prefix** `f1c3c13e…139f`, checked by every run (PASS).
- **Engines** `pt_engine.py` `726a5fa3…`, `pl_common.py` `d3e794ce…`, `jl_common.py` `125ebbf0…`, `mp_common.py` `9b357228…`.
  All are unchanged (PASS in every log).
- **Code.**
  - `scripts/pbm_common.py`: `ee51737a…` (run 1), then `5fd41f32…` from C1/C5 run 2 on (deviation 1).
  - `scripts/pbm_run.py`: `e1cf58fd…` (controls, C1/C5 runs 1–2), `79ef5a30…` (plane rows 16.25–19.50),
    `33b0a155…` (edge), `fb108ab0…` (edgefit) and `aed93bf1…` (plane rows 15.00–16.00, extras run 2, crossing, collect).
  - Later hashes differ only by the jobs added for the recorded extras, and by the start rule of deviation 2.
- **Logs** `results/pbm_*_runN_output.txt`:
  - controls run 1;
  - curve_LRT runs 1–2;
  - curve_composite runs 1–2;
  - plane_0_5, plane_5_12 and plane_12_19 run 1;
  - extra runs 1 (aborted, deviation 4) and 2;
  - edge run 1; edgefit run 1; crossing run 1; collect run 1.
- **Records**:
  - `pbm_controls.json`;
  - `pbm_curve_{LRT,composite}.json` (= `…_run2.json`), with run 1 kept as `…_run1.json`;
  - `pbm_plane_*.json`, `pbm_crossing.json`, `pbm_extra.json`, `pbm_edge.json`, `pbm_edgefit.json` and `pbm_collect.json`.

### Deviations

1. **The fit rule converged to a pole: run 1 → run 2 of C1 and C5.**
   - **What happened.** Below about 10^16.1 GeV (LRT) and 10^15.6 GeV (composite), the singlet quartic at the
     removal scale, λ_s, falls to 0. There the tree Schur complement λ_h − λ_hs²/λ_s has a pole, and M_h(n) jumps
     across 125.20 GeV.
   - Test M's bracket/grid rule then returned the pole itself: brentq's "root" at the discontinuity. Run 1 recorded
     that as a fit with M_h = 114.66 (10^16.00), 98.93 (10^15.75) and so on. For the composite content it recorded
     M_h = 108.97 (10^15.50), and 136.38 (10^15.25, inconsistent).
   - These are not fits by the protocol's own definition, M_h(n\*) = 125.20. The protocol's two statements (its target
     and its rule) disagree here, and the target is followed.
   - **What run 2 does.**
     - It validates |M_h(n\*) − 125.20| < 10⁻³ GeV.
     - If the rule's result fails that check, it scans n ∈ [0.25, 4.0] in steps of 0.05 with continuation.
     - A genuine bracket is a sign change of M_h − 125.20 between adjacent solved points with the same sign of λ_s at
       the removal scale, so no pole in between. It is refined by brentq, and continuity is checked
       (|M_h − 125.20| < 0.1 GeV at n\* ± 10⁻⁴).
     - A consistent root is preferred.
     - Points without a genuine root are recorded as having no fit.
   - Every secant point of run 1 is reproduced exactly by run 2.
   - **Run 1's literal output** would have given the label TARGET, with W_exp = [16.186, 17.774]. Its lower edge was an
     "M_t condition" edge interpolated from the pole point at 10^16.00 (M_t 174.26): a spurious edge, from a point
     that is not a fit. Run 2's label is the frozen rules applied to genuine fits.
2. **The plane's start states.**
   - Rows 16.25–19.50 started from run 1's C1 records, which at those points are identical to run 2's.
   - Rows 15.00–16.00 started from run 2's. For a row whose own C1 point is not a consistent fit, the start is the
     nearest consistent C1 solution. Without this, the rows below the fold would have started on the inconsistent
     n = 3.20 root at 10^15.25.
3. **C3 and C4 were not run, by the protocol's rule**: C1 has no consistent bracket of M_t = 172.57.
   - T-kn is therefore reported from recorded extras (§E), outside §1, which change no label:
     - the Jacobian and the engine spread at the point of closest approach (the consistent C1 grid point of least
       M_t, 10^16.50);
     - C3's procedure applied to the composite curve;
     - the fold and the fine lower edge (jobs `edge` and `edgefit`).
4. **The first run of the extras was aborted.** It read the C1 record before run 2 had replaced it, so it chose a
   pole point of run 1 as the point of closest approach. It is kept, annotated. Run 2 is the record.

### Controls

| control | result |
|---|---|
| K1 | prefix and the four engine hashes PASS in every log |
| K2 | n\* = 1.5583386 and M_t = 173.52766 GeV at M̄_Pl (Test M: 1.558339, 173.527657), from a start at n₀ = 1.50 → **PASS** |
| K3 | W1a: n\* 1.43046, M_t 172.9420 (1.4305, 172.942); W1b: n\* 1.64120, M_t 174.2489 (1.6412, 174.249) → **PASS** |
| K4 | M_Pl: n\* 1.620797, M_t 174.0194 (T4.C: 1.620797, 174.0194) → **PASS** |
| K5 | M_h(n = 1.00…2.00) at M̄_Pl = 143.085, 135.426, 127.149, 118.862, 110.896 (Test M S1: 143.085, 135.426, 127.149, 118.861, 110.896) → **PASS** |

### C1: the fitted curve (content LRT, M_h = 125.20 GeV exactly)

| log₁₀ k | 15.00 | 15.25 | 15.50 | 15.75 | 16.00 | 16.25 | 16.50 | 16.75 | 17.00 | 17.25 | 17.50 | 17.75 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| n\* | — | 3.2025 | — | — | — | 1.1955 | 1.2644 | 1.3189 | 1.3663 | 1.4089 | 1.4475 | 1.4827 |
| M_t (GeV) | — | 144.48 | — | — | — | 172.770 | 172.664 | 172.693 | 172.771 | 172.877 | 173.000 | 173.136 |
| status | no Q solution at any n | fit, inconsistent (λ_s < 0) | no fit (max 117.5) | no fit (max 120.8) | no fit (max 123.9) | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |

| log₁₀ k | 18.00 | 18.25 | 18.39 (M̄_Pl) | 18.50 | 18.75 | 19.00 | 19.25 | 19.50 |
|---|---|---|---|---|---|---|---|---|
| n\* | 1.5147 | 1.5437 | 1.5583 | 1.5699 | 1.5934 | 1.6142 | 1.6324 | 1.6480 |
| M_t (GeV) | 173.283 | 173.439 | 173.528 | 173.603 | 173.775 | 173.955 | 174.143 | 174.339 |

- "Max" is the largest M_h over consistent points of the n scan. Every ✓ point satisfies (a)–(d).
- **λ_s at the removal scale** falls from 0.31 (10^19.5) to 0.011 (10^16.25).
- **M_t along the curve** is not monotonic. It has a minimum of 172.66 GeV near 10^16.57, from a three-point parabola.
  Below that it rises again towards the fold.

### Windows and tolerances

- **W_exp (|M_t − 172.57| ≤ 0.58 GeV).**
  - Grid: [16.25, 17.774], width ≥ 1.52 decades (3.5 e-folds).
  - Fine (§E): [16.117, 17.774], width 1.66 decades (3.8 e-folds).
- **W_th (≤ 0.961 GeV):** [16.25, 18.392], width ≥ 2.14 decades. M̄_Pl is inside by 0.005 decades (173.528 against the
  edge 173.531).
- **T-k.** A principle that fixes k_tr only must put it at **10^16.12–10^17.77 GeV**:
  - 0.6–2.3 decades below M̄_Pl;
  - 1.1–2.8 decades above Λ_fit ≈ 10^14.99.
  - With the engine's own spread (W_th), the upper end is 10^18.39.
- **T-n.** A principle that fixes n only (k_tr fitted to M_h) must give **n ∈ [1.13, 1.49]**. On the grid it is
  [1.196, 1.486], and [1.196, 1.559] with the spread.
- **T-kn.** A principle that fixes both must satisfy two conditions:
  - It must reproduce the fitted curve to within **±0.009 in n at fixed k**, or ±0.04 decades in k at fixed n. That
    is, n − 0.24 log₁₀ k must be right to ±0.009, about 0.7 %.
  - It may sit anywhere along the curve inside W_exp.
  - At the closest approach the Jacobian is nearly singular: det J = −1.3 against entries of 6–26. That is expected:
    at the minimum of M_t along the M_h = 125.20 curve, the two gradients are parallel.
    - So M_h and M_t constrain almost the same combination there: n − 0.238 log₁₀ k to ±0.009, and n − 0.234 log₁₀ k
      to ±0.046.
    - The linearised parallelogram (±13.7 decades) is meaningless. The region's length along the curve is set by the
      curvature, i.e. by W_exp.
- **R_exp from C2 (recorded, bilinear, 193 of 209 points solved and consistent):** log₁₀ k ∈ [16.13, 17.92] and
  n ∈ [1.133, 1.511]. It agrees with the fine window. It extends slightly past 17.77, because off the curve M_h's
  ±0.22 GeV allows M_t 0.1 GeV lower.

### Located scales (records, not evidence)

| scale | log₁₀ k | M_t on the curve (GeV) | in W_exp | in W_th |
|---|---|---|---|---|
| Λ_fit | 14.995 | (173.30, extrapolated across five points without a consistent fit: no model behind it) | no fit exists there | — |
| M̄_Pl | 18.387 | 173.528 | no | yes (edge) |
| M_Pl | 19.087 | 174.020 | no | no |
| √0.3 M_Pl | 18.825 | 173.830 | no | no |
| √1.5 M_Pl | 19.175 | 174.086 | no | no |

### E. Recorded extras (outside §1; no label depends on them)

- **The end of the fitted curve** (`edge`, `edgefit`).
  - The largest consistent M_h(n) crosses 125.20 GeV at log₁₀ k ∈ (16.094, 16.102). That is a fold, where the fitted
    (upper) root merges with a lower one.
  - Descending from 10^16.25 in steps of 0.025, M_t on the fitted branch is 172.80, 172.84, 172.89, 172.96, 173.07
    and 173.34 GeV (at 16.225 … 16.100). There is no fit at 16.075.
  - So W_exp's lower edge, M_t = 173.15, lies at 10^16.117. The fold is at 10^16.10, with M_t ≈ 173.3 there.
  - The lower root at each k has M_t ≳ 174 and is outside the window.
- **At the closest approach (10^16.50, n\* 1.2644, M_t 172.664)**:
  - J = [[+6.095, −25.652], [+2.926, −12.524]] (GeV per decade, GeV per unit n).
  - Engine spread (Test M's variants, refitted): W2 +0.018, W5 +0.104, W6a −0.392, W6b +0.395, W7a −0.006, W7b +0.006,
    W10 +0.063, W11 +0.008. **W8 (m_ν3 = 0.058 eV) has no fit**: at fixed (k, n) it lowers M_h by 8.9 GeV, and the
    largest consistent M_h at this k is then 117.7 GeV.
  - So the lower part of the window is fragile against the seesaw input. The fold moves above 10^16.5 for
    m_ν3 = 0.058 eV. At M̄_Pl the same variant moved M_t by only +0.31 GeV in Test M.
  - Δ′_t(refit) = 0.395 GeV there, against the declared 0.381.
- **Composite content: C3's procedure.**
  - The crossing is at log₁₀ k_c = 17.205 (1.60 × 10¹⁷ GeV), with n_c = 1.3348 and M_t = 172.569.
  - J = [[+4.073, −29.927], [+2.316, −13.190]].
  - M_h fixes n − 0.136 log₁₀ k to ±0.0074, and M_t fixes n − 0.176 log₁₀ k to ±0.044. The linearised R_exp extents are
    ±1.30 decades and ±0.18 in n.

### C5: the composite content (recorded)

- **The fitted curve** exists from 10^15.75 upward. The fold is between 15.50 and 15.75: the largest consistent M_h at
  15.50 is 125.13 GeV by golden-section search.
- **M_t rises monotonically,** from 172.07 (10^15.75) to 174.07 GeV (10^19.5). It is 173.26 at M̄_Pl, the sibling of
  Test M.
- **The window.** W_exp is [15.75 (edge: no fit below), 18.21]. It contains the crossing at 10^17.20 and not M̄_Pl.
- **The effect of parity (LRT against composite).** It raises M_t at fixed k by +0.26 GeV above 10^17.5, growing to
  +0.62 GeV at 10^16.25. It moves the fold up by about half a decade.

### What it means

1. **The Planck-boundary route has a sharp target, and it is not the Planck scale.**
   - With M_h fitted by n, the multiple-point-plus-parity model reproduces M_t at 2σ only for transition scales
     10^16.12–10^17.77 GeV.
   - Both gravitational choices lie outside that window. M̄_Pl is inside only when the engine's own spread is added,
     and then at the edge. M_Pl, and T4's whole √g\* band, are out.
   - Test M's PASS at M̄_Pl was carried by its Δ_th, which was dominated by the k_tr variation itself. Mapped, the k_tr
     dependence moves the preferred scale 0.6–2.3 decades below M̄_Pl.
2. **The unification scale is excluded too.**
   - For k_tr ≲ 10^16.1 GeV no consistent n gives M_h = 125.20. The ν_R-line quartic run from zero at k_tr is too small
     at m_R (λ_s → 0), and the tree Schur complement drives M_h down.
   - So "criticality at the spectral scale Λ", one of the untried candidates of item 3b.2, is closed by the map.
3. **What a principle has to deliver.**
   - A new scale 1–3 decades above Λ and below M̄_Pl. Nothing in the construction is currently associated with it.
   - n on the fitted curve to about 0.7 % (T-kn). If it fixes only n, then n ∈ [1.13, 1.49].
   - The window's lower end is sensitive to the seesaw target m_ν3, through the fold. Its upper end moves by the
     engine's α_s spread (±0.39 GeV in M_t, about ±0.7 decades).
4. **A one-sided statement that needs no principle.** On the fitted curve M_t ≥ 172.66 GeV for every transition
   scale, with this engine. That is 0.3σ above the measured value, so it does not discriminate now. It is a floor any
   Planck-boundary principle in this model inherits (±0.4 GeV engine spread).

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| M_t monotonic along C1 (0.6–0.7 GeV per decade) | stated | **no**: minimum of 172.66 near 10^16.57, rising both ways; the slope grows from 0.42 GeV per decade at 10^17 to 0.78 at 10^19.5 |
| n\* rising with k | stated | yes (1.13 at the lower edge → 1.65 at 10^19.5) |
| crossing log₁₀ k_c ≈ 16.7 ± 0.4, n_c ≈ 1.34 | stated | **no crossing** for LRT: M_t stays above 172.57. The composite crosses at 17.20, n 1.33 |
| W_exp ≈ [15.5, 17.7], lower edge possibly the domain edge | stated | [16.12, 17.77], lower edge set by the M_t condition just above a fold at 16.10 |
| M̄_Pl and M_Pl outside W_exp; M̄_Pl at W_th's edge | stated | yes, exactly |
| J ≈ [[+4.3, −33], [+2.3, −13.4]] | stated | [[+6.1, −25.7], [+2.9, −12.5]] at the closest approach; [[+4.1, −29.9], [+2.3, −13.2]] at the composite crossing |
| consistency over [15.5, 19.5] | stated | only down to the fold at 10^16.10 |
| TARGET / TARGET (edge-limited) / NO TARGET / INCONCLUSIVE | 45 / 40 / 10 / 5 % | **TARGET (edge-limited)** on the grid; TARGET at fine resolution |
