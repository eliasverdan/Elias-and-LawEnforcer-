# The Gildener–Weinberg vacuum test with the bidoublet in the arena

*20 Oct 2026. Brief (the parent session, following the GW test's NOTE §7): "Run a frozen follow-up to the
Gildener–Weinberg vacuum test … The new test puts the bidoublet φ (1,2,2) in the arena alongside the 72-dim Majorana
field H. (a) Classical scale invariance for both H and φ … where does the mixed D5+doublet direction take the vacuum,
and does any κ keep φ = 0? (b) A declared positive bidoublet mass m_φ² at μ₀, with H massless at μ₀. Find the minimum
m_φ² that keeps φ = 0 stable at D5's GW point … Run the H mass this induces through the portal consistently … Then
ask whether D5 is still the vacuum, and over what κ band."*

**Status: frozen, run (run 1 in three parts), with two post-run diagnostics (P1, P2), each defined in the protocol
before it was run. Refereed: 0 MUST-FIX, 4 SHOULD-FIX, 11 MINOR, all accepted; the second pass found them applied and
added 3 MINOR, applied (§10). Uncommitted, by the author's decision (N1).**

- **Files** (all in `working/`).
  - **Frozen protocol:** `BD_FROZEN.txt`.
    - The frozen prefix's sha256 is 59bf253d…8a87. A witness with the hash and the time (09:58:02) was written to the
      session scratchpad before any run.
    - The text was not committed before the run, by the author's decision (N1).
    - Below the prefix: post-run notes N1–N5 and the diagnostics P1 and P2 (with an addendum to P1).
  - **Code:**
    - `bd_common.py`: the 80-field potential, the flow with block masses, the searches and both cases. It is unchanged
      since the freeze (byte-compared with `dev/bd_common_at_freeze.py`).
    - `bd_run.py`: the driver (one change, N2). `bd_task.py`: one process per κ (N2–N4).
    - `p1_valley.py`, `p2_glob.py`: the diagnostics (edited at 18:24, after cited runs, to make the output file
      settable; N5). `note_tables.py`: this NOTE's tables, printed from the result files (`note_tables_output.txt`).
    - The parent's `gw_common.py`, `e2e_common.py` and the record engine `ro_common.py` are imported unchanged.
    - `dev/`: the pre-freeze code tests, the code at the freeze with its hashes, and every diff; also the earlier
      versions of `bd_task.py` (as at N2 and N3) and of `p1_valley.py` and `p2_glob.py` (before the 18:24 edit),
      reconstructed, with their diffs (N5).
  - **Runs:**
    - development pass of phase K: `bd_rundev1_output.txt`;
    - run 1 part 1 (`bd_run1_part1_FAILED_brokenprocesspool_output.txt`): K, the κ_ref task and KR, then a pool
      failure (N2);
    - part 2 (`bd_run1_part2_output.txt`): the grid, the bisection and DIAG (N3, N4);
    - part 3 (`bd_run1_part3_output.txt`): κ = 1.000, its bisection, KR and LABELS;
    - results: `bd_run1.json`.
  - **Diagnostics:** `p1_valley*.json` and `p2_glob*.json` (one pair of files per run stream: none, `_B`, `_C`, `_D`),
    with their logs (`p1_valley_1.07_output.txt`, `p2_glob_1.07_output.txt`, `p2_glob_1.1_output.txt`,
    `p2_glob_stream{A,B,C,D}_output.txt`).
  - **Referee:** `referee.txt` (two passes), with its checks r1–r11 and its own potential and search tools (`r_own.py`,
    `r_search.py`) in `referee_checks/`; runs spoiled by a referee bug are kept and say so in their names. Its rebuilt
    κ = 1.010 states are in the session scratchpad (`bd_referee/`).
- **Tags:** [R] record, [C] computed here, [C, ref] computed by the referee, [A] derived, [I] inference.

## 0. Result

**Case (a), classical scale invariance for H and φ. Frozen verdict: PHI0-NOWHERE** [C]. No κ keeps φ = 0.

- **What goes flat first.** At every κ computed, the first direction of the full 80-field space to go flat carries
  a bidoublet component. It goes flat 1.2 e-folds before D5 at κ_ref (t₁ = −1.378 against t_D5 = −2.602) and up to
  4.9 e-folds before at κ = 1.000; the gap closes only as κ → 8/7.
  - From κ = 1.0075 up it is D5 plus the doublet that D5 leaves massless (the light-R doublet), exactly in that plane:
    k² − 16 Q d is zero to 3.3 × 10⁻¹² at t₁. At 1.000 and 1.005 it is the C4 decuplet plus the same doublet.
  - The cause is analytic [A, C]. The doublet's portal eigenvalue k along D5 is exactly 0 at μ₀ and runs negative at
    once: dk/dt = +0.168 to +0.172 at μ₀ for every κ in [0.95, 1.15] (DIAG). In the (D5, doublet) plane the quartic
    turns negative as soon as k² > 16 Q d, which happens strictly before Q_D5 reaches zero wherever k < 0.
- **Where the mixed direction takes the vacuum.**
  - **κ = 1.010–1.070: D5 plus the light doublet.** The GW point along the flat direction exists, its local minimum
    is the vacuum, and the 120-start search finds nothing lower.
    - φ share 0.39 (κ_ref) to 0.57 (1.010); the H part on D5's orbit; φ wholly in the light-R doublet.
    - The vacuum sits at |x| ≈ 2.9 μ₁. At κ_ref: μ₁ = 0.252 μ₀, V = −1.17 × 10⁻³ μ₀⁴, |φ| = 0.46 μ₀ = 4.5 × 10¹⁴ GeV.
    - So electroweak symmetry breaks at the PS scale, with |φ| = 2.8–4.5 × 10¹⁴ GeV across this range.
  - **κ = 1.000–1.0075: a colour-breaking mixed vacuum.** The H part is the colour-rank-4 decuplet C4 = I₄ ⊗ uuᵀ (the
    parent's lower-edge competitor), with φ again in the light doublet (share 0.58). It leaves only an SO(4) inside
    SU(4) unbroken (6 massless vectors): colour and electromagnetism are both broken (referee r4c).
    - At 1.000 and 1.005 it is first flat and global; the D5-type mixed state lies 20 % and 9.5 % higher.
    - At 1.0075 the D5 type is first flat but the C4 type is 3.7 % deeper (NOT-GLOBAL). The order swaps by 1.010.
  - **κ ≥ 1.100: no vacuum inside the EFT (NO-GW).** The GW radius along the flat direction lies beyond the wall.
    The flat direction's φ share falls (0.27 at 1.100, 0.003 at 1.1425) as the crossing approaches μ₀.
- **No κ keeps φ = 0** [C, A]. Up to κ = 1.070 the vacuum carries φ ≠ 0; from 1.100 there is no GW vacuum inside the
  EFT. The change lies in (1.070, 1.100] and was not bisected, since PHI0 holds on neither side. The analytic slope
  makes this structural.

**Case (b), a declared bidoublet mass with H massless at μ₀. Frozen verdict: RESCUED** [C], on the frozen D7b
intervals [1.010, 1.0175] and [1.0225, 1.1019] (κ_ref inside the second, width 0.079). **The frozen global test is
not reliable below κ ≈ 1.07, and P1 shows the band's part below 1.07 is an artefact; with P1's starts the band is
[1.07, 1.1019], which still contains κ_ref (§5). The referee confirms both with its own searches (r5).**

- **The threshold at D5's GW point (the brief's first question).** At κ_ref, m_th = 8.46 × 10⁻³ μ₀² (m_φ = 0.092 μ₀).
  - The tree estimate, −k ρ*²/u_φ, is 8.21 × 10⁻³ (the parent referee's M3 estimate was 8 × 10⁻³); the one-loop
    φ Hessian adds 3 %.
  - Across the computed κ, m_th scales with the GW scale: 2.4 × 10⁻⁶ μ₀² at κ = 1.000, 7.4 × 10⁻² at 1.1019.
- **The induced H mass, run consistently.** With m_th, the flow's block masses give m10²(μ*) = −4.02 × 10⁻⁴ μ₀² and
  m6²(μ*) = −3.78 × 10⁻⁴ at κ_ref.
  - That is 0.63 of the parent referee's leading-log estimate (−6.39 × 10⁻⁴); across the computed κ, 0.38–0.79 of it.
    The leading log overstates the running because the portal's mass coefficient falls from 2/b = 4.58 at μ₀ to 2.70 at
    t_D5 (κ_ref), and the H mass's own term works against the growth (referee r5, which reproduces u(t_D5) to 10⁻³).
  - Its term on the D5 ray at ρ*, m10² ρ*² = −9.5 × 10⁻⁶, is **1.19 times the whole GW depth** (V* = −8.0 × 10⁻⁶).
    The ratio is 3.3–3.8 for κ ≤ 1.0225, 2.1 at 1.05, 0.30–0.34 at 1.100–1.1019.
  - (The record's 5.0 × 10⁻⁴ μ₀² tolerance concerns a positive H mass and is not compared, as the parent referee's n2
    asked.)
- **Is D5 still the vacuum at m_th? No, at every κ (PHI-UNSTABLE).** The induced mass moves D5's vev out (κ_ref:
  ρ 0.1538 → 0.1656, depth −8.0 × 10⁻⁶ → −1.43 × 10⁻⁵), and the doublet is tachyonic again there (−1.10 × 10⁻³ μ₀²).
- **The self-consistent threshold** m_sc, where φ is marginal at the shifted D5 point: 9.74 × 10⁻³ μ₀² = 1.15 m_th at
  κ_ref, and 1.01–1.85 m_th across the computed κ.
- **The frozen ladder (1.05, 2, 4 m_sc, with GLOBAL):**
  - D7b at 1.05 m_sc for κ = 1.100 and 1.1019; at 2 m_sc for κ_ref (a mixed state 30 times deeper wins at 1.05 m_sc);
    at 4 m_sc for κ = 1.010–1.050 apart from 1.020;
  - not rescued at 1.000 and 1.005 (H-UNSTABLE: the colour-breaking decuplet directions), at 1.0075 and at 1.020
    (NOT-GLOBAL at every rung); NO-REF from 1.10375 up (D5's own GW point lies beyond the wall, the parent's ceiling).
- **P1 (post-run, defined before it was run): the frozen starts miss a far valley.**
  - The arena starts are scaled to the D5 point's radius. The competitor at the failing rungs is a mixed minimum of
    the potential at μ* of the same kind as case (a)'s vacuum (H part D5 or C4, φ in the light doublet): at 10 μ*
    (κ_ref) to 83 μ* (κ = 1.000), and 30–4 × 10⁵ times deeper than D5; at κ ≤ 1.010 it is the C4 type at the lower
    rungs.
  - The valley is physical: evaluated at its own scale μ₁, it is case (a)'s vacuum at the same radius (referee r7).
    At μ* it appears closer in and, at low κ, far too shallow: at 0.64, 0.52 and 0.37 of that radius and 5, 11 and 38
    times too shallow at κ = 1.0225, 1.0175 and 1.010.
  - From case (a)'s vacuum and from far plane directions, P1 finds that valley below D5 at **every** 4 m_sc pass
    (κ = 1.010–1.050: 19–21 of 21 starts). The frozen D7b there only means that no frozen start reached it.
  - P1 confirms the frozen D7b at κ_ref (2 m_sc), 1.100 and 1.1019 (1.05 m_sc): no start ends below D5 (of 21 at κ_ref;
    of 16 at 1.100 and 1.1019, where case (a) has no vacuum to start from).
  - So, with the frozen ladder, the band is [1.07, 1.1019], its lower edge in (1.05, 1.07), and κ_ref is inside.
- **P2 (post-run, defined before it was run): the smallest bidoublet mass that makes D5 the vacuum.**
  - At κ_ref, m_glob = 1.71 × 10⁻² μ₀² = 1.76 m_sc = 2.0 m_th (m_φ = 0.13 μ₀ = 1.3 × 10¹⁴ GeV). It is robust: the
    referee's own starts put it in (1.60, 1.75] × 10⁻², and in a two-scale reading the lifting mass is no higher.
  - At lower κ P2's one-scale values are m_glob/m_sc ≈ 6 at 1.050, 19 at 1.030 and 25–33 at 1.015–1.025. For
    κ ≤ 1.0225 they are lower bounds: the referee's two-scale estimate of the mass that lifts the far valley is 1.4–2.0
    times higher at 1.0225, 1.9–2.7 at 1.0175 and 3.8–5.2 at 1.010. 1.025–1.050 were not checked; at κ_ref the
    correction goes the other way.
  - **The window is robust for κ = 1.0175–1.1019:** the D5 point stays H-stable well above the lifting mass (up to
    0.094 and 0.375 μ₀² at 1.0175 and 1.0225, and 0.88 at κ_ref; referee r6).
  - **At κ = 1.010 it is marginal.** P2's starts miss a C4 + light-doublet valley 29 times deeper than D5 at P2's
    m_glob, and above 2.0–2.6 × 10⁻³ μ₀² the colour-breaking C4 decuplet (φ = 0) lies below D5 (referee r5). The
    one-scale window is about [6 × 10⁻⁴, 2–2.6 × 10⁻³]; in the two-scale reading it closes. κ = 1.015 was not checked.
  - **No window at κ = 1.000–1.0075.** At 1.000 and 1.005 the D5 point is H-unstable at every mass up to the cap; at
    1.0075 it turns H-unstable at about 18 m_sc (referee r6), before the valley is lifted.
  - The mass needed is of order μ₁: 0.17–0.65 μ₁ in P2's one-scale numbers, and about 0.35–0.5 μ₁ for κ = 1.010–1.07
    in the referee's two-scale estimate. At low κ that is tens of μ*, far above D5's own scale.
  - At m_glob the D5 vacuum is mass-driven for κ ≤ 1.07: the induced term exceeds the whole depth (1.16 times at
    κ_ref, 2.1–2.4 times for κ ≤ 1.05; 1.04–1.16 and 2.3–2.5 at the referee's two-scale lifting masses), so the
    quartic and log part is positive there. Near the top (1.100–1.1019) the term is 0.27–0.30 of the depth and the
    vacuum is still mostly generated.

**What it means [I] (§7).** Classical scale invariance for the whole declared sector (H and φ) does not select the
Standard Model vacuum: wherever the test finds a GW vacuum inside the EFT (κ ≤ 1.070; none from 1.100), the doublet
that D5 leaves massless condenses at the PS scale. D5 with φ = 0 needs a declared bidoublet mass of order the scale
where the full space goes flat (m_φ ≈ 0.3–0.65 μ₁); that mass then sets D5's vev through the negative H mass it
induces, so the PS scale is not generated by the GW mechanism alone. The scale-free reading of the parent test survives
only as a statement about the φ = 0 slice.

**Status: model building**, with the exchange, the scalar-sector boundary conditions and (in case b) a bidoublet mass
all declared.

## 1. What was frozen

- **The arena.** All 80 scalars: H (72) and the complex bidoublet φ (8), with the parent's coordinates for H and the
  record's basis for φ (D1). The parent's φ = 0 arena is the slice φ = 0.
- **The running.** T2 only: the parent's resummed RK4 flow of (λ, Y, g) on all 80 fields. The block masses (m10², m6²,
  mφ²) of the (10,1,3), (6,1,1) and (1,2,2) run in the same stages with the record's mass_beta_matrix (D2). T1 is not
  run (optional per the brief, fragile per the parent's S1).
- **The potential.** V_eff on the 80 fields: the tree mass term and quartic, and the one loop over all 80 scalars, all
  21 vectors and all 16 Weyl fermions with the run couplings (D3). At φ = 0 with no masses it is the parent's PotT2
  (K1). The EFT wall now acts on every fermion mass at the matching-scale Yukawas, Majorana and Dirac.
- **Case (a).** The first flat direction of the full space (A1, A2), the GW point along it (A3), its local minimum as
  the vacuum (A4), and a 120-start global search (A5). PHI0 needs the vacuum's φ share below 10⁻⁶ with its H part on
  D5's orbit (A6).
- **Case (b).** At D5's crossing t_D5 (the parent's scale μ*):
  - m_th, the smallest mφ²(μ₀) that makes the φ Hessian PSD at the parent's GW point, with the induced H masses off
    (B1);
  - the induced m10²(μ*) at m_th and its term on the D5 ray against the GW depth (B2);
  - at m_th with every induced mass on: the D5 radial minimum, its φ and H Hessians, and GLOBAL (B3);
  - m_sc, the smallest mφ²(μ₀) that makes the φ Hessian PSD at the shifted D5 minimum (B4), and a ladder 1.05, 2,
    4 × m_sc with GLOBAL (B5);
  - D7b(κ) holds if B3 or a rung passes (B6).
- **The grid.** The parent's T2 grid, with every PHI0 or D7b transition bisected to 2.5 × 10⁻³.
- **The labels.** (a) PHI0-KEPT / PHI0-ELSEWHERE / PHI0-NOWHERE; (b) RESCUED / RESCUED-ELSEWHERE / NOT-RESCUED, at
  κ_ref = 1.07 with the parent's width rule (0.005).
- **The expectation recorded before the run.**
  - (a) PHI0-NOWHERE with a D5-plus-doublet vacuum: borne out, with a colour-breaking variant at κ ≤ 1.0075 that was
    not foreseen.
  - (b) PHI-UNSTABLE at m_th: borne out. m_sc about 1.5–2 m_th: only partly (1.15 at κ_ref, 1.01–1.85 across κ). The
    expected induced mass (−6 × 10⁻⁴), term/depth (1.7) and shifted vev (0.18) all came out about 1.5 times smaller
    (−4.0 × 10⁻⁴, 1.19, 0.166), because the leading log overstates the running.
  - Left open: whether D5 is then global. It needs more than m_sc, and below κ ≈ 1.07 more than the ladder's 4 m_sc.

## 2. Validation [C]

All frozen checks pass (run 1 part 1; the development pass agrees within rounding, with 8 BLAS threads against 12).

| check | what | result |
|---|---|---|
| K1 | V_eff at φ = 0, no masses = the parent's PotT2 (t = 0 and the K2 point) | ≤ 1.3 × 10⁻¹⁵ |
| K2 | the RK4 step with masses: step 1 = gw_common.rk4_step; 4 steps reproduce the parent's K4 and the e2e referee's r7 masses | identical (0.0); closure 2.5 × 10⁻¹⁴ |
| K3 | analytic gradients (V_eff with and without masses, R80), 4 points × 6 directions | ≤ 6.6 × 10⁻⁸ |
| K4 | batched = single-point evaluation; the sparse quartic = the dense one | 3.5 × 10⁻¹⁵; 3.4 × 10⁻¹⁶ |
| K5 | scalar, vector, fermion mass matrices and the wall against independent constructions; odd-φ blocks of λ | ≤ 4.7 × 10⁻¹¹; 0 |
| K6 | the tree minimum on the 80-sphere (κ = 1.07): R_D5 R_d/(R_D5 + R_d), its φ share, D5 orbit, light doublet | equal to 13 digits |
| K7 | batched L-BFGS + polish = direct L-BFGS-B (10 starts) | 10/10, ≤ 2.5 × 10⁻¹⁴ |
| K8 | the tree doublet kernel of K_φ(QD5): 0 (×4), 1/(2b) (×4); the light-R doublet | exact |
| KR1 | t_D5 at κ_ref = the parent's | identical to 16 digits |
| KR2 | the reference GW point = the parent's ρ*, V* | 1.1 × 10⁻¹⁵ (ρ), 6.8 × 10⁻¹⁵ (V) |
| KR3 | the portal eigenvalues along D5 at t_D5 = the parent referee's r4b (−0.340049, +1.015086) | 1.7 × 10⁻⁷ |
| KR4 | the full 80-sphere minimum at t_D5 = r4c (−1.9068 × 10⁻², φ share 0.449) | −1.906802 × 10⁻², 0.4486 |

- Every κ's D5 crossing equals the parent's T2 crossing where the parent computed one (15 κ from 1.000 to 1.1425),
  to all 12 printed decimals.
- The sparse convention of D3: its premise (dropped entries below 1.2 × 10⁻¹⁹ max|λ|, kept ones above 10⁻¹²) failed at
  the 10⁻¹⁵ level. Dropped entries reached 6.0 × 10⁻¹⁶ max|λ| and kept ones went down to 2 × 10⁻¹⁵. The dense
  fallback handled it in 15 of 19 tasks; the counts suggest one state per task, but which state is not recorded. The
  referee finds the D3 matrix and every nonzero entry give the same V_eff to 2 × 10⁻¹⁴ (r2). The block closure
  residual stayed below 2.5 × 10⁻¹⁴.
- κ = 1.000 was computed twice (part 2, lost by N3; part 3); its logged numbers agree digit for digit.
- P1 and P2 recomputed the flows at seven κ; each reproduced the run's t_D5 to all printed digits (the check demands
  10⁻¹²).

## 3. Case (a): classical scale invariance for H and φ [C]

| κ | reason | t₁ | t_D5 | t₁ − t_D5 | μ₁/μ₀ | vacuum | H part | φ share | \|x\|/μ₁ | V_vac | \|φ\| (GeV) | arena on orbit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.000 | VACUUM | -2.063 | -6.914 | 4.85 | 0.127 | MIXED | C4 | 0.578 | 2.90 | -6.63e-5 | 2.74e+14 | 43/120 |
| 1.005 | VACUUM | -2.052 | -6.603 | 4.55 | 0.128 | MIXED | C4 | 0.578 | 2.90 | -6.91e-5 | 2.76e+14 | 43/120 |
| 1.0075 | NOT-GLOBAL | -2.046 | -6.445 | 4.40 | 0.129 | MIXED | D5 | 0.579 | 2.87 | -6.80e-5 | 2.76e+14 | 15/120 |
| 1.010 | VACUUM | -2.025 | -6.285 | 4.26 | 0.132 | MIXED | D5 | 0.574 | 2.87 | -7.42e-5 | 2.80e+14 | 56/120 |
| 1.015 | VACUUM | -1.982 | -5.962 | 3.98 | 0.138 | MIXED | D5 | 0.562 | 2.87 | -8.87e-5 | 2.90e+14 | 58/120 |
| 1.0175 | VACUUM | -1.960 | -5.798 | 3.84 | 0.141 | MIXED | D5 | 0.556 | 2.87 | -9.73e-5 | 2.95e+14 | 58/120 |
| 1.020 | VACUUM | -1.938 | -5.635 | 3.70 | 0.144 | MIXED | D5 | 0.550 | 2.88 | -1.07e-4 | 3.00e+14 | 58/120 |
| 1.0225 | VACUUM | -1.915 | -5.471 | 3.56 | 0.147 | MIXED | D5 | 0.544 | 2.88 | -1.18e-4 | 3.05e+14 | 58/120 |
| 1.025 | VACUUM | -1.892 | -5.307 | 3.41 | 0.151 | MIXED | D5 | 0.538 | 2.88 | -1.30e-4 | 3.11e+14 | 58/120 |
| 1.030 | VACUUM | -1.844 | -4.979 | 3.13 | 0.158 | MIXED | D5 | 0.525 | 2.88 | -1.59e-4 | 3.22e+14 | 58/120 |
| 1.050 | VACUUM | -1.632 | -3.717 | 2.09 | 0.196 | MIXED | D5 | 0.465 | 2.90 | -3.94e-4 | 3.78e+14 | 58/120 |
| 1.070 | VACUUM | -1.378 | -2.602 | 1.22 | 0.252 | MIXED | D5 | 0.393 | 2.93 | -1.17e-3 | 4.52e+14 | 58/120 |
| 1.100 | NO-GW | -0.901 | -1.280 | 0.38 | 0.406 | — | — | — | — | — | — | — |
| 1.101875 | NO-GW | -0.866 | -1.211 | 0.34 | 0.420 | — | — | — | — | — | — | — |
| 1.10375 | NO-GW | -0.832 | -1.143 | 0.31 | 0.435 | — | — | — | — | — | — | — |
| 1.1075 | NO-GW | -0.761 | -1.011 | 0.25 | 0.467 | — | — | — | — | — | — | — |
| 1.115 | NO-GW | -0.613 | -0.763 | 0.15 | 0.542 | — | — | — | — | — | — | — |
| 1.130 | NO-GW | -0.295 | -0.324 | 0.03 | 0.745 | — | — | — | — | — | — | — |
| 1.1425 | NO-GW | -0.008 | -0.008 | 0.00 | 0.992 | — | — | — | — | — | — | — |

NO-GW rows (the GW radius along the flat direction against the wall):

| κ | flat φ share | analytic s* | s_wall |
|---|---|---|---|
| 1.100 | 0.268 | 1.202 | 1.070 |
| 1.101875 | 0.258 | 1.244 | 1.063 |
| 1.10375 | 0.247 | 1.289 | 1.055 |
| 1.1075 | 0.227 | 1.384 | 1.041 |
| 1.115 | 0.183 | 1.606 | 1.013 |
| 1.130 | 0.088 | 2.210 | 0.959 |
| 1.1425 | 0.003 | 2.945 | 0.917 |

- **The first flat direction** is found by the node checks and the secant to |F| < 10⁻¹²; the 175-start check at t₁
  finds nothing below −10⁻¹⁰ at any κ (no CROSSING-MISSED). At κ ≥ 1.0075 it lies in the (D5, light doublet) plane
  (|k² − 16Qd| ≤ 3.3 × 10⁻¹² at t₁); at 1.000 and 1.005 it does not (k² − 16Qd = −5.3 × 10⁻³ and −1.7 × 10⁻³):
  there it is the C4 decuplet plus the doublet.
- **The GW point** is interior at every κ ≤ 1.070, at s*/μ₁ = 2.87–2.93, with the numerical and analytic radii
  equal to 15 digits at κ_ref (B = 7.9 × 10⁻³ along the flat direction). The local minimum moves it by about 1 %.
- **The scales at κ_ref:** μ₁ = 0.252 μ₀ = 2.5 × 10¹⁴ GeV; |q| = 0.58 μ₀ and |φ| = 0.46 μ₀; the largest fermion mass
  0.58 μ₀ = 5.7 × 10¹⁴ GeV; the heaviest vector 0.50 μ₀. Nine vectors stay massless (SU(3) × U(1)_em).
- **The global search.** 120 starts at every κ, of which 54 have φ = 0 and stay on that slice. On the slice they end
  at the origin, or (κ_ref) at D5's φ = 0 point at μ₁, 98 % shallower; none ends below the vacuum.
- **Scale variation (κ_ref, DIAG).** The GW point along the vacuum's direction at μ₁ e^{±1/2}: s = 0.760 and 0.759
  against 0.7385 at μ₁; V = −1.45 × 10⁻³ and −1.22 × 10⁻³ against −1.171 × 10⁻³. The radius moves by +3 % both ways,
  the depth by +24 % and +5 %.
- **The analytic slope (DIAG).** dk/dt at μ₀ on the light doublet is +0.168 to +0.172 for κ = 0.950, 0.955, …, 1.150.
  With k(0) = 0 exactly, k(t) ≈ 0.17 t just below μ₀, negative for every κ.

## 4. Case (b): a declared bidoublet mass [C]

| κ | μ*/μ₀ | ρ* | V* | m_th | m_th (tree) | m10²(μ*) at m_th | LL estimate | term/depth | at m_th | m_sc/m_th | frozen reason | P1 at the passing rung | m_glob/m_sc (P2) | m_glob (μ₀²) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.000 | 0.0010 | 1.672e-3 | -1.31e-13 | 2.37e-6 | 2.24e-6 | -1.81e-7 | -4.76e-7 | 3.84 | PHI-UNSTABLE | 1.846 | NOT-RESCUED:H-UNSTABLE/H-UNSTABLE/H-UNSTABLE | — | — (NO-WINDOW) | — |
| 1.005 | 0.0014 | 2.312e-3 | -4.62e-13 | 4.32e-6 | 4.11e-6 | -3.24e-7 | -8.29e-7 | 3.75 | PHI-UNSTABLE | 1.819 | NOT-RESCUED:H-UNSTABLE/H-UNSTABLE/H-UNSTABLE | — | — (NO-WINDOW) | — |
| 1.0075 | 0.0016 | 2.730e-3 | -8.82e-13 | 5.88e-6 | 5.59e-6 | -4.38e-7 | -1.10e-6 | 3.70 | PHI-UNSTABLE | 1.800 | NOT-RESCUED:NOT-GLOBAL/NOT-GLOBAL/NOT-GLOBAL | — | — (NO-WINDOW) | — |
| 1.010 | 0.0019 | 3.229e-3 | -1.70e-12 | 8.02e-6 | 7.64e-6 | -5.92e-7 | -1.46e-6 | 3.64 | PHI-UNSTABLE | 1.778 | D7b@4.0m_sc | P1-NOT-GLOBAL (21 bad) | 36.44 | 5.20e-4 |
| 1.015 | 0.0026 | 4.538e-3 | -6.41e-12 | 1.51e-5 | 1.44e-5 | -1.09e-6 | -2.60e-6 | 3.50 | PHI-UNSTABLE | 1.731 | D7b@4.0m_sc | P1-NOT-GLOBAL (21 bad) | 33.42 | 8.71e-4 |
| 1.0175 | 0.0030 | 5.389e-3 | -1.26e-11 | 2.07e-5 | 1.98e-5 | -1.48e-6 | -3.48e-6 | 3.43 | PHI-UNSTABLE | 1.707 | D7b@4.0m_sc | P1-NOT-GLOBAL (21 bad) | 32.00 | 1.13e-3 |
| 1.020 | 0.0036 | 6.405e-3 | -2.47e-11 | 2.84e-5 | 2.72e-5 | -2.02e-6 | -4.65e-6 | 3.34 | PHI-UNSTABLE | 1.681 | NOT-RESCUED:NOT-GLOBAL/NOT-GLOBAL/NOT-GLOBAL | — | 29.34 | 1.40e-3 |
| 1.0225 | 0.0042 | 7.615e-3 | -4.88e-11 | 3.91e-5 | 3.75e-5 | -2.74e-6 | -6.21e-6 | 3.26 | PHI-UNSTABLE | 1.655 | D7b@4.0m_sc | P1-NOT-GLOBAL (21 bad) | 26.91 | 1.74e-3 |
| 1.025 | 0.0050 | 9.054e-3 | -9.64e-11 | 5.38e-5 | 5.16e-5 | -3.72e-6 | -8.28e-6 | 3.16 | PHI-UNSTABLE | 1.627 | D7b@4.0m_sc | P1-NOT-GLOBAL (20 bad) | 24.68 | 2.16e-3 |
| 1.030 | 0.0069 | 1.279e-2 | -3.77e-10 | 1.01e-4 | 9.73e-5 | -6.82e-6 | -1.46e-5 | 2.96 | PHI-UNSTABLE | 1.569 | D7b@4.0m_sc | P1-NOT-GLOBAL (21 bad) | 19.03 | 3.03e-3 |
| 1.050 | 0.0243 | 4.821e-2 | -7.41e-8 | 1.12e-3 | 1.08e-3 | -6.54e-5 | -1.21e-4 | 2.05 | PHI-UNSTABLE | 1.335 | D7b@4.0m_sc | P1-NOT-GLOBAL (19 bad) | 5.66 | 8.46e-3 |
| 1.070 | 0.0741 | 1.538e-1 | -8.00e-6 | 8.46e-3 | 8.21e-3 | -4.02e-4 | -6.39e-4 | 1.19 | PHI-UNSTABLE | 1.152 | D7b@2.0m_sc | P1-GLOBAL (0 bad) | 1.76 | 1.71e-2 |
| 1.100 | 0.2780 | 5.931e-1 | -2.04e-3 | 6.76e-2 | 6.70e-2 | -1.95e-3 | -2.51e-3 | 0.34 | PHI-UNSTABLE | 1.014 | D7b@1.05m_sc | P1-GLOBAL (0 bad) | 1.00 | 6.85e-2 |
| 1.101875 | 0.2980 | 6.360e-1 | -2.72e-3 | 7.38e-2 | 7.33e-2 | -2.04e-3 | -2.59e-3 | 0.30 | PHI-UNSTABLE | 1.010 | D7b@1.05m_sc | P1-GLOBAL (0 bad) | 1.00 | 7.46e-2 |
| 1.10375 | 0.3189 | — | — | — | — | — | — | — | — | — | NO-REF | — | — | — |
| 1.1075 | 0.3639 | — | — | — | — | — | — | — | — | — | NO-REF | — | — | — |
| 1.115 | 0.4662 | — | — | — | — | — | — | — | — | — | NO-REF | — | — | — |
| 1.130 | 0.7231 | — | — | — | — | — | — | — | — | — | NO-REF | — | — | — |
| 1.1425 | 0.9916 | — | — | — | — | — | — | — | — | — | NO-REF | — | — | — |

The ladder rungs (frozen GLOBAL; P1 at the same masses where it was run):

| κ | rung | mφ² (μ₀²) | D5 ρ | depth | frozen | bad | competitor | φ share | \|x\|/μ* | dV/\|depth\| | P1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.000 | 1.05 m_sc | 4.60e-6 | 2.318e-3 | -1.11e-12 | H-UNSTABLE | — | —  | — | — | — | P1-NOT-GLOBAL |
| 1.000 | 2.0 m_sc | 8.76e-6 | 2.643e-3 | -2.51e-12 | H-UNSTABLE | — | —  | — | — | — | P1-NOT-GLOBAL |
| 1.000 | 4.0 m_sc | 1.75e-5 | 3.192e-3 | -6.84e-12 | H-UNSTABLE | — | —  | — | — | — | P1-NOT-GLOBAL |
| 1.005 | 1.05 m_sc | 8.26e-6 | 3.179e-3 | -3.74e-12 | H-UNSTABLE | — | —  | — | — | — | P1-NOT-GLOBAL |
| 1.005 | 2.0 m_sc | 1.57e-5 | 3.619e-3 | -8.36e-12 | H-UNSTABLE | — | —  | — | — | — | P1-NOT-GLOBAL |
| 1.005 | 4.0 m_sc | 3.15e-5 | 4.359e-3 | -2.25e-11 | H-UNSTABLE | — | —  | — | — | — | P1-NOT-GLOBAL |
| 1.0075 | 1.05 m_sc | 1.11e-5 | 3.732e-3 | -6.91e-12 | NOT-GLOBAL | 40 | MIXED C4 | 0.535 | 79.1 | -1.84e+5 | P1-NOT-GLOBAL |
| 1.0075 | 2.0 m_sc | 2.12e-5 | 4.243e-3 | -1.54e-11 | NOT-GLOBAL | 6 | MIXED C4 | 0.535 | 78.8 | -8.05e+4 | P1-NOT-GLOBAL |
| 1.0075 | 4.0 m_sc | 4.23e-5 | 5.103e-3 | -4.10e-11 | NOT-GLOBAL | 1 | MIXED D5 | 0.547 | 74.2 | -2.34e+4 | P1-NOT-GLOBAL |
| 1.010 | 1.05 m_sc | 1.50e-5 | 4.388e-3 | -1.28e-11 | NOT-GLOBAL | 32 | MIXED C4 | 0.540 | 76.9 | -1.63e+5 | P1-NOT-GLOBAL |
| 1.010 | 2.0 m_sc | 2.85e-5 | 4.980e-3 | -2.83e-11 | NOT-GLOBAL | 6 | MIXED C4 | 0.539 | 76.6 | -7.15e+4 | P1-NOT-GLOBAL |
| 1.010 | 4.0 m_sc | 5.70e-5 | 5.980e-3 | -7.52e-11 | D7b | 0 | —  | — | — | — | P1-NOT-GLOBAL |
| 1.015 | 1.05 m_sc | 2.74e-5 | 6.092e-3 | -4.51e-11 | NOT-GLOBAL | 26 | MIXED D5 | 0.545 | 72.0 | -1.24e+5 | P1-NOT-GLOBAL |
| 1.015 | 2.0 m_sc | 5.21e-5 | 6.890e-3 | -9.77e-11 | NOT-GLOBAL | 4 | MIXED D5 | 0.544 | 71.7 | -5.53e+4 | P1-NOT-GLOBAL |
| 1.015 | 4.0 m_sc | 1.04e-4 | 8.233e-3 | -2.55e-10 | D7b | 0 | —  | — | — | — | P1-NOT-GLOBAL |
| 1.0175 | 1.05 m_sc | 3.71e-5 | 7.184e-3 | -8.49e-11 | NOT-GLOBAL | 24 | MIXED D5 | 0.543 | 70.0 | -1.10e+5 | P1-NOT-GLOBAL |
| 1.0175 | 2.0 m_sc | 7.06e-5 | 8.112e-3 | -1.82e-10 | NOT-GLOBAL | 4 | MIXED D5 | 0.542 | 69.7 | -4.90e+4 | P1-NOT-GLOBAL |
| 1.0175 | 4.0 m_sc | 1.41e-4 | 9.671e-3 | -4.70e-10 | D7b | 0 | —  | — | — | — | P1-NOT-GLOBAL |
| 1.020 | 1.05 m_sc | 5.02e-5 | 8.474e-3 | -1.60e-10 | NOT-GLOBAL | 23 | MIXED D5 | 0.540 | 67.5 | -9.38e+4 | P1-NOT-GLOBAL |
| 1.020 | 2.0 m_sc | 9.56e-5 | 9.551e-3 | -3.40e-10 | NOT-GLOBAL | 4 | MIXED D5 | 0.539 | 67.2 | -4.23e+4 | P1-NOT-GLOBAL |
| 1.020 | 4.0 m_sc | 1.91e-4 | 1.137e-2 | -8.68e-10 | NOT-GLOBAL | 1 | MIXED D5 | 0.537 | 66.4 | -1.51e+4 | P1-NOT-GLOBAL |
| 1.0225 | 1.05 m_sc | 6.80e-5 | 9.993e-3 | -3.02e-10 | NOT-GLOBAL | 26 | MIXED D5 | 0.537 | 64.6 | -7.80e+4 | P1-NOT-GLOBAL |
| 1.0225 | 2.0 m_sc | 1.29e-4 | 1.124e-2 | -6.34e-10 | NOT-GLOBAL | 5 | MIXED D5 | 0.536 | 64.3 | -3.54e+4 | P1-NOT-GLOBAL |
| 1.0225 | 4.0 m_sc | 2.59e-4 | 1.335e-2 | -1.60e-9 | D7b | 0 | —  | — | — | — | P1-NOT-GLOBAL |
| 1.025 | 1.05 m_sc | 9.19e-5 | 1.178e-2 | -5.68e-10 | NOT-GLOBAL | 22 | MIXED D5 | 0.534 | 61.4 | -6.31e+4 | P1-NOT-GLOBAL |
| 1.025 | 2.0 m_sc | 1.75e-4 | 1.322e-2 | -1.18e-9 | NOT-GLOBAL | 5 | MIXED D5 | 0.533 | 61.0 | -2.88e+4 | P1-NOT-GLOBAL |
| 1.025 | 4.0 m_sc | 3.50e-4 | 1.566e-2 | -2.95e-9 | D7b | 0 | —  | — | — | — | P1-NOT-GLOBAL |
| 1.030 | 1.05 m_sc | 1.67e-4 | 1.633e-2 | -1.99e-9 | NOT-GLOBAL | 23 | MIXED D5 | 0.528 | 54.1 | -3.79e+4 | P1-NOT-GLOBAL |
| 1.030 | 2.0 m_sc | 3.18e-4 | 1.824e-2 | -4.04e-9 | NOT-GLOBAL | 4 | MIXED D5 | 0.526 | 53.7 | -1.75e+4 | P1-NOT-GLOBAL |
| 1.030 | 4.0 m_sc | 6.36e-4 | 2.148e-2 | -9.84e-9 | D7b | 0 | —  | — | — | — | P1-NOT-GLOBAL |
| 1.050 | 1.05 m_sc | 1.57e-3 | 5.659e-2 | -2.38e-7 | NOT-GLOBAL | 18 | MIXED D5 | 0.480 | 25.2 | -1.85e+3 | P1-NOT-GLOBAL |
| 1.050 | 2.0 m_sc | 2.99e-3 | 6.157e-2 | -4.23e-7 | NOT-GLOBAL | 3 | MIXED D5 | 0.472 | 24.4 | -7.73e+2 | P1-NOT-GLOBAL |
| 1.050 | 4.0 m_sc | 5.98e-3 | 7.026e-2 | -8.99e-7 | D7b | 0 | —  | — | — | — | P1-NOT-GLOBAL |
| 1.070 | 1.05 m_sc | 1.02e-2 | 1.668e-1 | -1.56e-5 | NOT-GLOBAL | 18 | MIXED D5 | 0.368 | 9.7 | -3.02e+1 | P1-NOT-GLOBAL |
| 1.070 | 2.0 m_sc | 1.95e-2 | 1.755e-1 | -2.31e-5 | D7b | 0 | —  | — | — | — | P1-GLOBAL |
| 1.100 | 1.05 m_sc | 7.20e-2 | 5.989e-1 | -2.37e-3 | D7b | 0 | —  | — | — | — | P1-GLOBAL |
| 1.101875 | 1.05 m_sc | 7.83e-2 | 6.407e-1 | -3.11e-3 | D7b | 0 | —  | — | — | — | P1-GLOBAL |

- **m_th** follows the GW scale: m_th/μ*² = 2.40 (κ = 1.000) to 0.83 (1.1019). m_th exceeds the tree estimate by
  0.7–5.8 %.
- **The induced masses.** m10²(μ*)/m_th and m6²(μ*)/m_th are −0.076 and −0.071 at κ = 1.000, −0.048 and −0.045 at
  κ_ref, and −0.028 and −0.027 at 1.1019; the leading-log estimate overstates them by 1.3–2.6 times.
- **At m_th** the D5 point is a radial minimum at every κ, but φ is unstable there: the threshold at the parent's point
  is not enough once the induced mass is on.
- **m_sc** lies 1.01–1.85 times above m_th. The window above it reaches the EFT cap mφ²(μ₀) = 1 at every κ but 1.1019,
  where the D5 radial minimum reaches the grid end at mφ²(μ₀) = 0.222.
- **At κ = 1.000 and 1.005** the D5 point is H-unstable at every rung: 12 degenerate H eigenvalues between −5.0 × 10⁻⁸
  and −5.1 × 10⁻⁷ μ₀² (the tolerance is 2–8 × 10⁻¹⁴). The induced negative H mass opens the colour-breaking decuplet
  directions: the 12 modes are pure (10,1,3) on the quark–quark entries, and a polish along the lowest ends at the
  C4 decuplet, 1.1–1.8 times deeper than D5 (referee r4b).
- **Scale variation (κ_ref, DIAG).** At μ* e^{±1/2} the reference point is at ρ = 0.1607 and 0.1522 (the parent's
  numbers); the D5 point is marginally φ-unstable at m_sc and stable at 1.05 m_sc in both: m_sc moves by under 5 %.

## 5. The post-run diagnostics P1 and P2 [C]

Both were defined in `BD_FROZEN.txt`, below the prefix and dated, before they were run. They do not change any frozen
label.

- **Why P1.** At κ = 1.010–1.030 every failing rung lost to a mixed point at |x| = 54–77 μ*, 10⁴–10⁵ times deeper
  than D5, and the number of frozen starts reaching it fell from 22–32 to 4–6 to 0–1 along the ladder, although the
  declared mass changed its energy by far less than its depth.
- **P1** minimises V_eff at μ* with the same masses from case (a)'s vacuum (rescaled ×0.5–2) and from 16 plane
  directions at 10–80 μ*. Like the frozen GLOBAL it evaluates every point with the couplings at μ*, the scale of D5's
  GW point; the valley's own scale is μ₁ (see the Reading and §8).

| κ | point | mφ² (μ₀²) | frozen | P1 | bad / starts | deepest | φ share | \|x\|/μ* | dV/\|depth\| |
|---|---|---|---|---|---|---|---|---|---|
| 1.000 | m_th | 2.37e-6 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.521 | 82.8 | -4.40e+5 |
| 1.000 | 1.05m_sc | 4.60e-6 | H-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.521 | 82.6 | -2.29e+5 |
| 1.000 | 2.0m_sc | 8.76e-6 | H-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.520 | 82.4 | -9.85e+4 |
| 1.000 | 4.0m_sc | 1.75e-5 | H-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.519 | 81.9 | -3.43e+4 |
| 1.005 | m_th | 4.32e-6 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.531 | 80.9 | -3.83e+5 |
| 1.005 | 1.05m_sc | 8.26e-6 | H-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.531 | 80.8 | -2.03e+5 |
| 1.005 | 2.0m_sc | 1.57e-5 | H-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.530 | 80.5 | -8.81e+4 |
| 1.005 | 4.0m_sc | 3.15e-5 | H-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.529 | 80.0 | -3.09e+4 |
| 1.0075 | m_th | 5.88e-6 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.550 | 75.2 | -2.87e+5 |
| 1.0075 | 1.05m_sc | 1.11e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.550 | 75.1 | -1.54e+5 |
| 1.0075 | 2.0m_sc | 2.12e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.549 | 74.8 | -6.71e+4 |
| 1.0075 | 4.0m_sc | 4.23e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.547 | 74.2 | -2.34e+4 |
| 1.010 | m_th | 8.02e-6 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.549 | 74.7 | -2.70e+5 |
| 1.010 | 1.05m_sc | 1.50e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.548 | 74.6 | -1.47e+5 |
| 1.010 | 2.0m_sc | 2.85e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.548 | 74.3 | -6.46e+4 |
| 1.010 | 4.0m_sc | 5.70e-5 | D7b | P1-NOT-GLOBAL | 21/21 | MIXED | 0.546 | 73.6 | -2.26e+4 |
| 1.015 | m_th | 1.51e-5 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.545 | 72.2 | -2.20e+5 |
| 1.015 | 1.05m_sc | 2.74e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.545 | 72.0 | -1.24e+5 |
| 1.015 | 2.0m_sc | 5.21e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.544 | 71.7 | -5.53e+4 |
| 1.015 | 4.0m_sc | 1.04e-4 | D7b | P1-NOT-GLOBAL | 21/21 | MIXED | 0.542 | 71.0 | -1.95e+4 |
| 1.0175 | m_th | 2.07e-5 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.543 | 70.1 | -1.90e+5 |
| 1.0175 | 1.05m_sc | 3.71e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.543 | 70.0 | -1.10e+5 |
| 1.0175 | 2.0m_sc | 7.06e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.542 | 69.7 | -4.90e+4 |
| 1.0175 | 4.0m_sc | 1.41e-4 | D7b | P1-NOT-GLOBAL | 21/21 | MIXED | 0.540 | 69.0 | -1.74e+4 |
| 1.020 | m_th | 2.84e-5 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.541 | 67.7 | -1.60e+5 |
| 1.020 | 1.05m_sc | 5.02e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.540 | 67.5 | -9.38e+4 |
| 1.020 | 2.0m_sc | 9.56e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 20/21 | MIXED | 0.539 | 67.2 | -4.23e+4 |
| 1.020 | 4.0m_sc | 1.91e-4 | NOT-GLOBAL | P1-NOT-GLOBAL | 20/21 | MIXED | 0.537 | 66.4 | -1.51e+4 |
| 1.0225 | m_th | 3.91e-5 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.538 | 64.8 | -1.30e+5 |
| 1.0225 | 1.05m_sc | 6.80e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.537 | 64.6 | -7.80e+4 |
| 1.0225 | 2.0m_sc | 1.29e-4 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.536 | 64.3 | -3.54e+4 |
| 1.0225 | 4.0m_sc | 2.59e-4 | D7b | P1-NOT-GLOBAL | 21/21 | MIXED | 0.534 | 63.5 | -1.26e+4 |
| 1.025 | m_th | 5.38e-5 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.535 | 61.5 | -1.03e+5 |
| 1.025 | 1.05m_sc | 9.19e-5 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.534 | 61.4 | -6.31e+4 |
| 1.025 | 2.0m_sc | 1.75e-4 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.533 | 61.0 | -2.88e+4 |
| 1.025 | 4.0m_sc | 3.50e-4 | D7b | P1-NOT-GLOBAL | 20/21 | MIXED | 0.531 | 60.2 | -1.03e+4 |
| 1.030 | m_th | 1.01e-4 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.528 | 54.3 | -5.95e+4 |
| 1.030 | 1.05m_sc | 1.67e-4 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.528 | 54.1 | -3.79e+4 |
| 1.030 | 2.0m_sc | 3.18e-4 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.526 | 53.7 | -1.75e+4 |
| 1.030 | 4.0m_sc | 6.36e-4 | D7b | P1-NOT-GLOBAL | 21/21 | MIXED | 0.523 | 52.7 | -6.15e+3 |
| 1.050 | m_th | 1.12e-3 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.482 | 25.4 | -2.53e+3 |
| 1.050 | 1.05m_sc | 1.57e-3 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.480 | 25.2 | -1.85e+3 |
| 1.050 | 2.0m_sc | 2.99e-3 | NOT-GLOBAL | P1-NOT-GLOBAL | 21/21 | MIXED | 0.472 | 24.4 | -7.73e+2 |
| 1.050 | 4.0m_sc | 5.98e-3 | D7b | P1-NOT-GLOBAL | 19/21 | MIXED | 0.451 | 22.2 | -1.33e+2 |
| 1.070 | m_th | 8.46e-3 | PHI-UNSTABLE | P1-NOT-GLOBAL | 21/21 | MIXED | 0.377 | 10.0 | -4.44e+1 |
| 1.070 | 1.05m_sc | 1.02e-2 | NOT-GLOBAL | P1-NOT-GLOBAL | 17/21 | MIXED | 0.368 | 9.7 | -3.02e+1 |
| 1.070 | 2.0m_sc | 1.95e-2 | D7b | P1-GLOBAL | 0/21 | PHI0 | 0.000 | 3.3 | -1.07e-14 |
| 1.100 | m_th | 6.76e-2 | PHI-UNSTABLE | P1-NOT-GLOBAL | 16/16 | MIXED | 0.010 | 3.1 | -5.55e-4 |
| 1.100 | 1.05m_sc | 7.20e-2 | D7b | P1-GLOBAL | 0/16 | PHI0 | 0.000 | 3.0 | -3.47e-15 |
| 1.101875 | m_th | 7.38e-2 | PHI-UNSTABLE | P1-NOT-GLOBAL | 16/16 | MIXED | 0.005 | 3.1 | -1.79e-4 |
| 1.101875 | 1.05m_sc | 7.83e-2 | D7b | P1-GLOBAL | 0/16 | PHI0 | 0.000 | 3.0 | -3.49e-15 |

- **P2** scans mφ² = m_sc 2^j (j = 0, 1, …) up to the window's top with the frozen arena set plus P1's starts, then
  bisects to a ratio of 1.05.

| κ | m_sc (μ₀²) | P2 | m_glob (μ₀²) | m_glob/m_sc | m_glob/m_th | bracket | √m_glob/μ₁ | D5 ρ at m_glob | depth | induced term/depth |
|---|---|---|---|---|---|---|---|---|---|---|
| 1.000 | 4.38e-6 | NO-WINDOW | — | — | — | [5.74e-1, —] | — | — | — | — |
| 1.005 | 7.87e-6 | NO-WINDOW | — | — | — | [5.16e-1, —] | — | — | — | — |
| 1.0075 | 1.06e-5 | NO-WINDOW | — | — | — | [6.94e-1, —] | — | — | — | — |
| 1.010 | 1.43e-5 | WINDOW | 5.20e-4 | 36.44 | 64.8 | [4.98e-4, 5.20e-4] | 0.17 | 1.257e-2 | -2.66e-9 | 2.28 |
| 1.015 | 2.61e-5 | WINDOW | 8.71e-4 | 33.42 | 57.9 | [8.34e-4, 8.71e-4] | 0.21 | 1.658e-2 | -7.44e-9 | 2.33 |
| 1.0175 | 3.53e-5 | WINDOW | 1.13e-3 | 32.00 | 54.6 | [1.08e-3, 1.13e-3] | 0.24 | 1.905e-2 | -1.25e-8 | 2.35 |
| 1.020 | 4.78e-5 | WINDOW | 1.40e-3 | 29.34 | 49.3 | [1.34e-3, 1.40e-3] | 0.26 | 2.156e-2 | -1.94e-8 | 2.38 |
| 1.0225 | 6.47e-5 | WINDOW | 1.74e-3 | 26.91 | 44.5 | [1.67e-3, 1.74e-3] | 0.28 | 2.438e-2 | -3.03e-8 | 2.40 |
| 1.025 | 8.75e-5 | WINDOW | 2.16e-3 | 24.68 | 40.1 | [2.07e-3, 2.16e-3] | 0.31 | 2.757e-2 | -4.71e-8 | 2.41 |
| 1.030 | 1.59e-4 | WINDOW | 3.03e-3 | 19.03 | 29.9 | [2.90e-3, 3.03e-3] | 0.35 | 3.423e-2 | -9.83e-8 | 2.43 |
| 1.050 | 1.50e-3 | WINDOW | 8.46e-3 | 5.66 | 7.6 | [8.10e-3, 8.46e-3] | 0.47 | 7.598e-2 | -1.37e-6 | 2.09 |
| 1.070 | 9.74e-3 | WINDOW | 1.71e-2 | 1.76 | 2.0 | [1.64e-2, 1.71e-2] | 0.52 | 1.733e-1 | -2.11e-5 | 1.16 |
| 1.100 | 6.85e-2 | WINDOW | 6.85e-2 | 1.00 | 1.0 | [—, 6.85e-2] | 0.64 | 5.989e-1 | -2.36e-3 | 0.30 |
| 1.101875 | 7.46e-2 | WINDOW | 7.46e-2 | 1.00 | 1.0 | [—, 7.46e-2] | 0.65 | 6.407e-1 | -3.09e-3 | 0.27 |

The table is P2's one-scale result with P2's starts. The referee's checks change two things (below): for κ ≤ 1.0225
(checked at 1.010, 1.0175 and 1.0225; 1.025–1.050 not checked) the m_glob values are one-scale lower bounds, and at
κ = 1.010 P2's m_glob is not GLOBAL.

- **Reading.**
  - The frozen D7b at 4 m_sc for κ ≤ 1.050 is a start-coverage artefact; the frozen ladder with P1's starts gives the
    band [1.07, 1.1019]. The referee's own searches confirm the artefact at 1.0225 (67 of 150 own starts end in the far
    valley) and the D7b at κ_ref (2 m_sc) and at 1.101875 (1.05 m_sc) (r5).
  - **The far valley is a one-scale object** (referee S1, r7). At its own scale μ₁ (the couplings at t₁, the masses
    run to t₁) it is case (a)'s vacuum at the same radius, lifted by the mass term. At μ* it sits closer in and, at low
    κ, is far too shallow: at 0.64, 0.52 and 0.37 of that radius and 5.2, 11 and 38 times too shallow at κ = 1.0225,
    1.0175 and 1.010 (each at its lowest computed mass; r11). At 1.0225 and 4 m_sc it lies at 63.5 μ*, 1.26 × 10⁴
    |D5 depth| below D5 at μ*, against 99 μ* and 6.6 × 10⁴ at μ₁. So for κ ≤ 1.0225 P2's m_glob is a one-scale lower
    bound (1.025–1.050 not checked). The mass above which the valley at μ₁ lies above V(0) (the two-scale lifting mass)
    is:

| κ | P2 m_glob, one scale (μ₀²) | two-scale lifting mass (μ₀², referee r7) | ratio |
|---|---|---|---|
| 1.070 | 1.71e-2 | (1.40, 1.71]e-2 | ≤ 1 |
| 1.0225 | 1.74e-3 | (2.5, 3.5)e-3 | 1.4–2.0 |
| 1.0175 | 1.13e-3 | (2.2, 3.0)e-3 | 1.9–2.7 |
| 1.010 | 5.20e-4 | (2.0, 2.7)e-3 | 3.8–5.2 |

- **Reading, continued.**
  - At κ_ref the shift goes the other way (at μ₁ the valley is 30–40 % shallower than at μ*), so the frozen RESCUED
    holds in both readings; the referee's own starts put the one-scale m_glob in (1.60, 1.75] × 10⁻².
  - **The window is robust for κ = 1.0175–1.1019.** The D5 point stays H-stable far above the lifting mass (to
    0.094 μ₀² at 1.0175, 0.375 at 1.0225 and at least 0.88 at κ_ref; r6), and the C4 decuplet stays at least 13 %
    above D5 up to 10⁻² μ₀², at both scales (r7's logs: 13–39 % at 1.0175, 23–51 % at 1.0225). At 1.100–1.1019
    m_glob = m_sc.
  - **At κ = 1.010 the window is marginal** (referee S2). P2's start set (the frozen arena plus P1's D5-plane starts)
    has the same kind of gap as the frozen one: no start in the (C4, light doublet) plane at large radius, although
    case (a)'s C4 + doublet minimum there is only 2.8 % above its vacuum. With 150 own starts the referee finds P2's
    m_glob NOT-GLOBAL (a C4 + light-doublet valley at 61.8 μ*, 29 |D5 depth| below D5), so the one-scale m_glob is in
    (5.2, 6.5] × 10⁻⁴. Above 2.0–2.6 × 10⁻³ μ₀² the colour-breaking C4 decuplet with φ = 0 lies below D5, before the
    local H-instability (H-stable to 4.16 × 10⁻³, unstable from 4.34 × 10⁻³; r6). The one-scale window is about
    [6 × 10⁻⁴, 2–2.6 × 10⁻³]. In the two-scale reading the valley lifts only at 2.0–2.7 × 10⁻³, where the C4 decuplet
    takes over: no window, or a sliver within the uncertainty. κ = 1.015 (no saved state) was not checked.
  - **No window at κ = 1.000–1.0075.** At 1.000 and 1.005 the D5 point is H-unstable at every mass up to the cap. At
    1.0075 P2's scan first finds it H-unstable at 32 m_sc; the onset lies between 16 and 32 m_sc (referee: 18.2 m_sc =
    1.93 × 10⁻⁴ μ₀², stable at 17.45 m_sc, the same 12 modes; r6), below any lifting mass.
  - **The window's upper end** can come from a global competitor before any local H-instability, as the C4 decuplet
    does at 1.010; elsewhere the local ends are r6's above. P2 itself computes only the lower end.
  - **The mass needed** (referee S4). In P2's one-scale numbers √m_glob/μ₁ rises from 0.17 (1.010) to 0.65 (1.1019), a
    factor 3.8 while μ₁ changes by 3.2, so they track neither μ₁ nor μ* (√m_glob/μ* = 12.2 to 0.92). With the two-scale
    lifting masses the ratio is 0.33–0.40 at κ = 1.010–1.0225 and 0.47–0.52 at κ_ref: close to a fixed fraction of μ₁.

## 6. Run history and post-run notes [C]

- **N1:** the frozen text was not committed before the run, by the author's decision. The freeze rests on the pinned
  hash and the scratchpad witness; the code at the freeze is archived and byte-compared. This departs from E2E R6 and
  the parent NOTE's S7 disposition ("the next test's will be"), as the referee notes (S3).
- **N2:** after the κ_ref task, a pool worker died on a Windows queue-handle error and the pool broke, losing κ = 1.000.
  The driver now starts one process per κ (`bd_task.py`); no deciding path changed.
- **N3:** the empty results directory in the scratchpad was deleted at 12:48 by something outside the run, and the
  finished κ = 1.000 result could not be written. The directory was recreated with a placeholder; κ = 1.000 was rerun
  in part 3 with identical numbers.
- **N4:** tasks launched after 15:16 save their states (compressed) for P1, P2 and the referee.
- **N5** (after the referee, its S3): `p1_valley.py` and `p2_glob.py` were edited at 18:24, after cited runs, without a
  recorded diff. The edit only made each output file name settable for a second run stream (unset, it is the old
  name). N5 lists the runs that used the earlier versions (P2 at κ_ref, P1 and P2 at 1.100, stream A); the earlier
  versions are reconstructed in `dev/` with the diff, as is `bd_task.py` at N2 and N3 (replacing N3's and N4's
  fragments). The appended P1 and P2 definitions carry a date but no time, hash or witness; the referee's file-time
  reconstruction (r1) is consistent with "defined before it was run", with margins of minutes (P1) and seconds (P2).
  For the next test: write the hash and time of any appended diagnostic to the witness before running it, and commit
  the frozen text before the first run.
- None of these touched `bd_common.py`, a K check or a decision rule.

## 7. What it means [I]

- **Case (a).** With classical scale invariance for the whole declared sector, the doublet that D5 leaves massless
  is driven tachyonic by the running at once below μ₀, and a mixed direction goes flat first at every κ. The GW vacuum
  then breaks electroweak symmetry at the PS scale (|φ| ≈ 2.7–4.5 × 10¹⁴ GeV). For κ ≤ 1.0075, where the deepest state
  is the C4 decuplet plus the doublet, colour and electromagnetism break too (only an SO(4) inside SU(4) survives).
  This is the parent referee's M3 carried to its end: the scale-free declared sector does not select the SM vacuum.
- **Case (b).** A declared bidoublet mass can keep φ = 0, but:
  - the threshold computed at D5's GW point (m_th) is not enough, because the H mass it induces moves the vacuum;
  - the self-consistent threshold is not enough either: D5 must also beat the mixed valley, which sits at the scale
    μ₁ where the full space goes flat;
  - the mass that does it is of order μ₁ (m_φ ≈ 0.17–0.65 μ₁ in P2's one-scale numbers, about 0.35–0.5 μ₁ for
    κ = 1.010–1.07 in the referee's two-scale estimate), far above D5's own scale at low κ (tens of μ*), and there
    the induced H mass term outweighs the whole GW depth for κ ≤ 1.07. The PS scale is then set by the declared
    bidoublet mass through the portal, not by dimensional transmutation;
  - and the window is robust only for κ = 1.0175–1.1019: at 1.010 the colour-breaking C4 decuplet takes over at about
    the mass that lifts the valley, and below 1.010 there is none.
- **For the record's picture.** The parent test's INSIDE stands as a statement about the φ = 0 slice. On the full
  declared sector the Majorana-sector mechanism needs a heavy bidoublet (near the PS scale), and the light electroweak
  doublet is then a separate question: the hierarchy problem in its scale-free form, as the parent NOTE §7 said, now
  quantified. This connects to the record's declared doublet splitting (START_HERE's list of declared inputs).
- **Model building throughout.** Nothing here derives D5 from the bundle; the exchange, the boundary conditions and the
  bidoublet mass are declared.
- *Pointer added 21 Oct 2026:* `notes/vacuum_gw_fulldensity_2026-10/` (frozen, refereed; its §0 and §6) followed this
  test up with the exchange coupled to the whole right-handed density.
  - Step 1 corrects the assumption behind it: the record's spectral Dirac–Majorana cross term is 4, not 2, so the
    doublet ordering flips only at κ = 2 and the up-type doublet stays the heavier one in the whole window
    (FLIP-ABOVE-WINDOW). The bottom-type doublet is no longer massless at D5 (k_d = κ g² per unit T).
  - Its vacuum check, DOUBLET-DEEPER: in either coupling, tuning the up-type doublet light by a declared mass
    destabilises D5 (at tree level for any φ quartic; in the GW case at κ = 1.00–1.10). So the exchange route cannot
    supply the vacuum-bit loop's light up-type doublet (TARGET §4) within the mass-tuning class.

## 8. Scope and limits

- **One renormalisation scale per analysis** (μ₁ in (a), μ* in (b)), as frozen. In (b) the competing valley lies 10–83
  μ* away, where the masses are of order μ₁ and the one-loop logarithms are large (ln(s²/μ*²) ≈ 4.6–8.8). The referee
  evaluated it at μ₁ (r7; table in §5): there it is case (a)'s vacuum at the same radius.
  - At low κ the one-scale valley is 5–40 times too shallow and sits at 0.4–0.65 of case (a)'s radius (5.2, 11 and 38
    times, and 0.64, 0.52 and 0.37, at κ = 1.0225, 1.0175 and 1.010; r11), worse as κ falls. At κ_ref it is about
    1.5 times too deep (30–40 % shallower at μ₁).
  - So for κ ≤ 1.0225 (checked at 1.010, 1.0175 and 1.0225) P2's m_glob is a one-scale lower bound, 1.4–5.2 times
    below the two-scale lifting mass, the factor growing as κ falls. 1.025–1.050 were not checked; the ratio passes
    through 1 somewhere in (1.0225, 1.07). κ_ref's value is robust, and P1's finding (the far valley exists) is
    strengthened.
  - D5's own depth also moves with the scale in this mass-driven regime (1.8–3.2 times deeper at μ₁ near P2's m_glob;
    r11). This does not change the lifting masses, since just below them the valley is still hundreds of times deeper
    than D5.
  - The frozen labels are decided at one scale, as frozen; this caveat concerns the post-run diagnostics.
- **T2 only; one family; one loop; Landau gauge.** The mediators' mixed gauge–mediator loops are not included (E2E R7).
- **The EFT domain.** Three thresholds are in use, all on the fermion masses at the matching-scale Yukawas: the radial
  grid ends where the largest reaches 0.98 μ₀; the classification flags a wall point when a mass² exceeds 0.98 μ₀²
  (mass > 0.99 μ₀); the wall potential acts on masses above μ₀. The declared mass is capped at mφ²(μ₀) ≤ μ₀².
  - The case-(a) upper edge (NO-GW from 1.100) is this ceiling and is soft, as in the parent: there the analytic GW
    radius along the flat direction lies 12–17 % beyond s_wall.
  - The top of the case-(b) band is the same soft ceiling: at 1.101875 the D5 point of the passing rung sits 1 % inside
    the grid end (ρ = 0.6407 against 0.6475; r5), and NO-REF follows from 1.10375.
- **The global searches** use finite start sets. P1 showed one systematic gap of the frozen set (far valleys in the
  (D5, light doublet) plane) and closed it with targeted starts. P2's extended set has the same kind of gap in the
  (C4, light doublet) plane, which matters at κ = 1.010 (referee S2). P2 was not rerun; a rerun would add (C4, light
  doublet) plane starts at 10–80 μ*. Other gaps are not excluded.
- **The electroweak scale** itself is outside the test.

## 9. Record updates

- Applied 21 Oct 2026 at the author's request, in the commit that adds this note: a dated pointer in
  `notes/vacuum_gw_2026-10/NOTE.md` §6–§7 to this test: on the full sector the vacuum is MIXED wherever a
  GW vacuum exists inside the EFT, and keeping φ = 0 needs a bidoublet mass m_φ² ≈ (0.3–0.65 μ₁)² (robust for
  κ = 1.0175–1.1019, marginal at 1.010, none below; 1.015 unchecked).

## 10. Referee and dispositions

Referee: `working/referee.txt` (20 Oct), with checks r1–r10 and its own potential and search tools in
`working/referee_checks/`; runs spoiled by a referee bug are kept and say so in their names. With an independent
potential (equal to `Pot80` to 2 × 10⁻¹⁴) and independent searches it reproduces both frozen verdicts and the deciding
numbers. It found 0 MUST-FIX, 4 SHOULD-FIX and 11 MINOR items, all accepted.

| item | disposition |
|---|---|
| S1, the far valley is a one-scale object; P2's low-κ m_glob are one-scale lower bounds | Accepted (§0, §5 with the r7 table, §7, §8): the direction and size of the one-scale error stated; P2's low-κ values called lower bounds and their implied precision dropped; κ_ref's value kept as robust. |
| S2, at κ = 1.010 P2's starts miss a C4 + doublet valley, and the C4 decuplet bounds the window | Accepted (§0, §5, §7, §8, §9): the window is robust for κ = 1.0175–1.1019 and marginal at 1.010, with 1.015 unchecked; P2's start-set gap and the global upper end stated. P2 not rerun. |
| S3, protocol hygiene | Accepted: N5 in `BD_FROZEN.txt` (below the prefix, whose hash is unchanged) records the 18:24 edit and the runs that used the earlier versions, which are reconstructed in `dev/` with diffs, as is `bd_task.py` at N2 and N3; §6 and "Files". The freeze stays uncommitted by the author's decision (N1); N5 carries the recommendation for the next test. |
| S4, "m_glob tracks μ₁" overstates | Accepted (§0, §5, §7, §9): "of order μ₁", with P2's one-scale and the referee's two-scale ranges. §9 says (0.3–0.65 μ₁)²: the referee's 0.6 is extended to include the band's top, where m_glob = m_sc (√m_glob/μ₁ = 0.64–0.65; D7b there confirmed by r5). |
| m1–m11 | Accepted: the eigenvalue range, with m3's evidence (§4); 18 m_sc at 1.0075 (§0, §5); electromagnetism broken by the C4 + doublet vacuum (§0, §7); the scale-variation numbers along the vacuum's direction (§3); "m_th exceeds the tree estimate by 0.7–5.8 %" (§4); 22–32 starts (§5); D3's premise (§2); the three EFT thresholds and the soft top of the case-(b) band (§8); the leading log explained (§0); "across the computed κ" and the expectation (§0, §1). |

**Second pass** (dispositions check, appended to `referee.txt`, 20 Oct; its check r11 only reads the referee's own
logs and the result files):
- All 15 items are applied correctly, with the numbers traced to r1–r11. N5 is only appended (the prefix is
  unchanged), and every reconstruction in `dev/` differs from the next version only by the change its note names.
- It accepts all five departures from its wording: 0.3–0.65 μ₁; the exact start counts; bounding the case-(a)
  statement by the computed κ; "reaches the grid end"; and the 1 % margin at 1.101875 only. The last corrects its m9:
  at 1.100 the D5 point is 7.5 % inside the grid end.
- Three new MINOR items, all applied:
  - n1: "lower bound" restricted to κ ≤ 1.0225, where it was checked; 1.025–1.050 not checked (§0, §5, §8);
  - n2: the one-scale valley's error given per κ (5.2, 11 and 38 times too shallow; 0.64, 0.52 and 0.37 of the
    radius), and D5's depth change as 1.8–3.2 (§0, §5, §8);
  - n3: the case-(a) statements bounded by the computed κ; the change to NO-GW lies in (1.070, 1.100] (§0).
- Corrected after the second pass, from the referee's r7 logs: the C4 decuplet's margin above D5 at κ = 1.0175 and
  1.0225 is at least 13 % up to 10⁻² μ₀² (13–39 % and 23–51 %), not 16–27 % (§5).
