# The mixing threshold β_E\* on the subcritical and second-potential branches

*16 October 2026. Follow-up to `../mixing_threshold_2026-10-16/NOTE.md` (its next step 2 and §7) on the branches of
`../einstein_block_diagonal_2026-10-15/NOTE.md` (its §2.4, §3.1–3.2). Exploratory and not refereed. Nothing outside this
folder was changed. Nothing is committed.*

## Files and verification

| file | contents |
|---|---|
| `subcritical_mixing_checks.py` | one script, sections A (exact structure), B (the engine's threshold), C (the bifurcation end), D (the models M2 and M1), E (the corner with β_E ≠ 0): `python subcritical_mixing_checks.py [A ... E]`. It imports `../matter_window_hairy_2026-10-15/matter_window_hairy_checks.py` (HW: engine, saddles, reduced action), `../einstein_block_diagonal_2026-10-15/einstein_block_diagonal_checks.py` (EB: `BRANCH_SPECS`, `job_branch`, `tp_data`) and `../mixing_threshold_2026-10-16/mixing_threshold_checks.py` (MT: `forms_b`, `tp_blocks_b`, `Ntp`, `pencil`, `m2`, `zero_mode_norm`, `full_excess`) and runs on all cores but one. |
| `subcritical_mixing_checks_log.txt` | full run: **22/22 checks pass** (A 4, B 5, C 4, D 3, E 6), 542 s on 11 worker processes |

Method tags as in the earlier notes:
- `[symbolic]`: sympy identities or exact algebra.
- `[numerical]`: Chebyshev collocation and Gauss quadrature (the hairy note's engine), N = 40, with N = 56 checks.
  Thresholds are bisected to 2·10⁻⁴ in β_E after a 41-point scan to 0.98 × the W2 edge, as in MT.
- `[numerical, sampled]`: the same, on grids.

## Summary

Notation as in MT: s = −(1+nλ)/n, β = β_E, G = G_λ + 2β p tr h + C p² (Einstein frame, ω ≡ 1, K₀ = 1). β\* is the
smallest β > 0 with an LMS excess on a saddle. In the corner, ρ = C/s and b = β/s. All saddles have φ̄ > 0.

| question | answer | where |
|---|---|---|
| The engine's β\* on the subcritical branches (task 1) | **It depends on the branch, not just on the hair.** On g₄ = −3 there is **no threshold near the bifurcation** and every onset is a high-frequency pair (\|Im μ\| = 6–22) at 0.70–0.96 × the W2 edge, earlier with the hair: 1.161 → 0.863 along φ_h = 0.5 … 2.0 at λ = −½. On g₄ = −1 there is none at φ_h = 0.2 (λ = −½, −0.3); the low-frequency pair of the supercritical branch appears only at larger hair, twice as a **closed island** (the pair crosses Re μ = 0 out and back). The stable g₄ = −½ branch and the second potential behave like the supercritical branch. | B1, B3, B4 |
| What the excess is made of (canonical count 1) | **One complex pair, at every one of the 67 onsets.** The canonical mode stays a real negative mode of positive norm on both sides of β\*; n_W = 0 and the mode index is the canonical count throughout. The rule never under-counts. | B2 |
| The sign of β | **For φ̄ > 0 the binding sign is β > 0 on every saddle and metric.** β < 0 fails only at 2 of 75 saddle-metric pairs, and later (\|β\*(−)\| > β\*(+)). Since (φ̄, β) ≅ (−φ̄, −β) exactly, a metric must pass both signs, and the threshold of a mirror pair of saddles is β\*(+). | A4, B5 |
| K(λ) and β₀ for the second potential (task 2) | K₁₅(λ) at its own r_b = 1.064984: 0.4870, 0.5115, 0.5851, **0.6835**, 0.8217, **1.1797**, 2.0982 for λ = −0.26 … −0.9, so **β₀ = 1.2096 (λ = −½), 0.9207 (λ = −¾)** at C = 1. Quadratic law and C-independence exact. | C1 |
| Does the small-amplitude β\* approach β₀? | **On the stable branches, yes**: the second potential and g₄ = −¼, −½ (canonical count 0) extrapolate to β₀ to 0.12–0.17 %. The two signs average out the linear term: (β\*(+) + \|β\*(−)\|)/2 = β₀ to 0.05 %. | C2 |
| … and on the unstable subcritical branches? | **No, and this is exact.** On g₄ = −1, −2, −3 (canonical count 1 from the bifurcation on) there is no excess below 0.95 × the edge at φ_h = 0.02 … 0.1, although β₀ is inside the window. The bifurcation end is a Jordan unfolding whose two near-zero roots have product ∝ σ_eff, the hair level with everything else integrated out. **β\* → β₀ exists iff σ_eff > 0, iff the hairy branch is thermodynamically stable near the bifurcation.** On g₄ ≤ −1 one root stays negative, real and of positive norm across β₀, so the canonical count is carried across. | A2, C3, C4 |
| M2 where A_pp has a negative level and θ₁ < 0 (task 3) | **A lower bound everywhere** (at most 0.1 % above the engine on 75 saddle-metric pairs), but **not an approximation on the unstable branches.** On the θ₁ < 0 saddles of g₄ = −3 and −1 it crosses far too early, down to 5 % of β\*, and it flags thresholds the engine does not have. It even predicts a bifurcation end on g₄ = −1, −2 that the engine lacks. On the stable g₄ = −½ lens saddles (also A_pp indefinite, θ₁ < 0) it is within 17 %, as on the supercritical branch. | D1–D3 |
| Why M2 fails there | M2's index is n₋(S_p) = [σ₁ < 0], the trace-dressed scalar level. On the unstable branches the trace response cures the hair level in the (t, p) system (σ₁ > 0) while the full problem keeps it negative: the York TT sector carries the r₊ direction (the r₊-eliminated scalar block of the canonical action is negative there). M2 then sees a pair that the full problem never forms. | C4, D1, D3 |
| The corner with β ≠ 0 (task 4) | **The corner theorem extends**: with C = ρs and β = bs the excess is that of the corner pencil (A, M ⊗ [[−1, b], [b, ρ]]), to 1·10⁻⁵ on 10 cases. Each saddle has one b_z: a lens C < ρ\*(b) s for b > b_z, nothing below, ρ\*(b) increasing. **b_z < 0 exactly where θ₁ < 0.** So β > 0 widens the β = 0 lens and **creates a corner failure on A_pp > 0 saddles** for b > b_z = 0.06–0.33 (supercritical, second potential), and on the θ₁ > 0 subcritical saddle for b > 12.7. β < 0 shrinks the lens and closes it at b_z. | E1, E2 |
| A rigorous part | The split trace ⊕ {(bp, p)} is N-orthogonal for every ρ. Where H₊₊(b) = A_pp + 2bA_tp + b²A_tt > 0 the corner is provably safe (EB's definite-block lemma). This b-interval lies strictly below b_z on all 11 saddles, is nearly sharp (b_z − b₊ = 0.005–0.06), and is empty where σ₁ < 0. | A3, E3 |
| s ≪ β | The corner pencil tends to (A, [[0, X], [X, κP]]), κ = C/β. For β > 0 the excess grows as κ → 0 (12–44 at κ = 0.01) and vanishes above κ\* = 0.27–2.5. **The corner of the window fails on every hairy saddle for β > 0 and C ≲ κ\*β**, with a growing tower of pairs; for β < 0 nothing fails. The engine agrees with the corner pencil at all 60 tested points. | E4 |
| How the lens and the β threshold combine | **One failure region.** At fixed (s, β) the failing C form an initial segment of the window. In the corner it is the cone ρ < ρ\*(β/s), whose β = 0 section is EB's lens. On g₄ = −3, φ_h = 1.3 the C = 1 threshold of B is that region's edge passing C = 1: at s = 0.05 the β = 0 lens closes for small \|β\| of either sign, a region reopens at β ≈ 0.2, grows, and reaches C = 1 at β ≈ 0.81 (B1: 0.806). The corner pencil (= M1) contains the engine's region everywhere, so it is conservative but loose away from the corner. | E5, E6 |

---

## 1. Setup

- **Theory, cavity, sector.** As in the hairy note: Einstein frame, V = 2Λ + m²φ²/2 + g₄φ⁴/4, F₀ = 2, Z = 1, Λ = −3,
  LMS's cavity r₀ = 3√(3/11), static l = 0 sector (a, b, c, p), Dirichlet data and LMS's wall condition.
- **Saddles** (a subset of EB's `BRANCH_SPECS`, built with `EB.job_branch`), 25 for the thresholds:

| branch | (m², g₄) | r_b | saddles used | θ₁ | canonical count |
|---|---|---|---|---|---|
| sub | (−10, −3) | 0.800703 | φ_h = 0.1, 0.5, 0.8, 1.0 \| 1.05, 1.1, 1.3, 1.5, 2.0 | > 0 \| < 0 | 1 |
| g4m1 | (−10, −1) | 0.800703 | φ_h = 0.2, 0.5, 1.0, 1.5 | < 0 | 1 |
| g4m05 | (−10, −½) | 0.800703 | φ_h = 0.1, 0.5, 1.0 | < 0 | 0 (stable) |
| second | (−15, 2) | 1.064984 | φ_h = 0.2, 0.5, 0.8, 1.1, 1.3, 1.5, r₊ = 0.45, 0.3, 0.2 | > 0 (A_pp > 0) | 0 ×7, then 1, 1 |

  Added here:
  - small-amplitude saddles φ_h = 0.02, 0.05, 0.1 on g₄ = −3, −2, −1, −½, −¼ (m² = −10) and on the second potential,
    with Schwarzschild–AdS at each r_b;
  - two supercritical controls (g₄ = 1, φ_h = 0.5, 1.0).
- **Metrics.** (λ, C) = (−½, 1), (−¾, 1), (−0.3, 1), with W2 edges 1.2247, 1.5, 0.9487. C = 1 lies outside every
  β = 0 lens (EB: C\* ≤ 0.30), so the count at β = 0 is canonical on every saddle used. Both signs of β are scanned.
- **Engines and models.**
  - The excess: LMS count minus canonical count, from the hairy note's w-penalty engine (`HW.run`, via `MT.full_excess`).
  - M2: MT's (t, p) system on the explicit slice (`MT.m2`).
  - M1: MT's pure-trace pencil (A, N_tp).
  - The corner pencil (A, [[−T, bX], [bX^T, ρP]]) on MT's `tp_blocks_b`.
  - The reduced canonical action's Hessian (HW): H_rr, the scalar block at fixed r₊, and the scalar block with r₊
    eliminated, H_pp − H_pr H_rr⁻¹ H_rp.

## 2. Exact structure

### 2.1 The corner pencil with β = bs (A1, A3, A4)

- **The norm is a Kronecker product.** For ω ≡ 1 the trace, scalar and cross masses are one matrix, T = P = X = M (A4,
  to 10⁻¹⁵). So N_tp = M ⊗ [[−s, β], [β, C]] = s M ⊗ R(b, ρ), R = [[−1, b], [b, ρ]].
  - **M1 at (s, β, C) is the corner pencil at (ρ, b) = (C/s, β/s)**, up to the factor s in the eigenvalues.
- **The two-level model (A1).** With H = [[−m, a], [a, ν]] (conformal level m > 0, scalar level ν, hair coupling a) and
  N = R(b, ρ), the roots have product (mν + a²)/(ρ + b²) and sum (mρ + ν + 2ab)/(ρ + b²).
  - ν < 0: the product is positive iff θ = m + a²/ν < 0 (EB's lens criterion). The lens is ρ < ρ\*(b) = −(ν + 2ab)/m:
    it moves linearly in b and closes at b_z = −ν/(2a).
  - θ > 0: the product is negative, so one root has Re < 0 for every (ρ, b), and there is no excess.
  - ν > 0 (A_pp > 0): the product is positive, and the excess is 2 iff ρ < −(ν + 2ab)/m. **With b ≠ 0 the corner fails
    for b beyond b_z = −ν/(2a), on A_pp > 0 saddles too.** EB's corner theorem (a) needs the trace–scalar split to be
    N-orthogonal, and b ≠ 0 breaks that.
- **The N-orthogonal split (A3).** With t′ = t − bp, N = −M t′² + (ρ + b²) M p², for every ρ.
  - V₋ = {(t, 0)} carries A_tt < 0; V₊ = {(bp, p)} carries H₊₊(b) = A_pp + 2bA_tp + b²A_tt.
  - By EB's definite-block lemma, **H₊₊(b) > 0 implies Re μ > 0 for every eigenvalue, at every ρ**: a provably safe
    b-interval.
  - Concavity in t gives H₊₊(b) ≤ S_p as forms. So the bound exists only where σ₁ > 0.

### 2.2 The bifurcation end as a Jordan unfolding (A2)

- **The reduced pencil.** Near μ = 0 eliminate everything except the hair mode u (slice norm n = C∫u² − β²K) and its
  Jordan partner w (H w = N u at β₀). The 2 × 2 pencil ([[ν, a], [a, h]], [[n, c], [c, m]]) has, symbolically:
  - product of the two roots −hσ_eff/c² at n = 0, with σ_eff = ν − a²/h the hair level with everything else
    integrated out;
  - at the bifurcation (ν = a = 0), a partner root nh/(nm − c²) with norm m − c²/n.
- **Forwards below β₀ needs h < 0.** MT found that the rule reads the transition forwards for β < β₀. Otherwise the
  partner would be a negative mode of negative norm for 0 < n ≪ 1. So h < 0.
- **Then the sum has the sign of n**, and two cases follow:
  - **σ_eff > 0:** both roots have Re > 0 below β₀ and Re < 0 above it. This is the excess 2 of the bifurcation end,
    β\* = β₀ − cφ_h + O(φ_h²).
  - **σ_eff < 0:** the product is negative, one root is negative on both sides of β₀, and the count does not change.
- **The sign of σ_eff is the canonical count.** By Haynsworth, σ_eff < 0 iff the hairy saddle's canonical count exceeds
  the trivial saddle's (0 here). **The bifurcation end exists iff the hairy branch is thermodynamically stable near the
  bifurcation.**
- MT's "forwards iff β < β₀" is a statement about the zero mode's norm. Its visible consequence, the excess on the hairy
  side for β > β₀, needs σ_eff > 0.

### 2.3 The mirror symmetry (A4)

- p → −p maps the problem on (φ̄, β) to the one on (−φ̄, −β). The engine reproduces this to the last digit (deviation 0
  on 3 points), while β and −β on one saddle differ (counts 3 vs 1, 2 vs 0, 2 vs 0).
- The ±φ̄ saddles are both present (V is even), so a metric with β ≠ 0 must pass both signs on one saddle.

## 3. Results

### 3.1 The engine's threshold (B1–B5)

β\* (bisected, N = 56 brackets), with the crossing pair's \|Im μ\| in brackets; "a–b" is an island:

| branch | λ = −½ (edge 1.2247) | λ = −¾ (edge 1.5) | λ = −0.3 (edge 0.9487) |
|---|---|---|---|
| g₄ = −3, φ_h = 0.1, 0.5, 0.8, 1.0 (θ₁ > 0) | –, 1.1610, 1.0946, 1.0523 (10.1–11.1) | 1.4338, 1.3409, 1.2733, 1.2298 (6.3–6.8) | –, –, 0.8975, 0.8597 (15.8–16.7) |
| g₄ = −3, φ_h = 1.05, 1.1, 1.3, 1.5, 2.0 (θ₁ < 0) | 1.0420, 1.0316, 0.9917, 0.9532, 0.8633 (11.2–12.8) | 1.2191, 1.2087, 1.1685, 1.1311, 1.0487 (6.6–6.9) | 0.8506, 0.8416, 0.8063, 0.7724, 0.6903 (16.9–21.5) |
| g₄ = −1, φ_h = 0.2, 0.5, 1.0, 1.5 | –, 1.1649 (9.8), **0.5806–0.7713** (1.7), 0.4291 (3.6) | 1.4112, 1.3462, 1.2407 (6.2–6.3), **0.3422–0.6522** (2.2) | –, –, 0.6331 (2.5), 0.4851 (5.0) |
| g₄ = −½, φ_h = 0.1, 0.5, 1.0 | 1.0601 (0.07), 0.7892 (0.59), 0.5589 (2.3) | 0.8236 (0.07), 0.5770 (0.44), 0.4554 (1.4) | –, 0.9205 (0.70), 0.6122 (3.1) |
| second, φ_h = 0.2 … 1.5, r₊ = 0.45, 0.3, 0.2 | 0.9615, 0.7546, 0.6327, 0.5731, 0.5610, 0.5637, 0.5701, 0.5817, 0.5834 (0.60 → 6.7) | 0.7144, 0.5700, 0.5345, 0.5503, 0.5774, 0.6119, 0.6340, 0.6603, 0.6607 (0.53 → 4.1) | –, 0.8552, 0.6547, 0.5485, 0.5156, 0.5014, 0.4991, 0.5018, 0.5038 (2.2 → 10.5) |

- **Brackets (B1).** N = 56 confirms every bracket (excess 0 at β\* − 0.002, > 0 at β\* + 0.002) and both island ends.
  Where there is no threshold, N = 56 agrees at 0.98 × the edge. No scan shows a negative excess.
- **Composition (B2).** At all 67 onsets the excess is one complex pair (n_negnorm = 0, n_W = 0, mode index =
  canonical count). On the 39 onsets on canonical-count-1 saddles the canonical mode is a real negative mode of positive
  norm on both sides of β\*: the canonical count is carried across untouched. Further above β\* a pair can reach the
  real axis and split into a negative-norm unstable mode and its partner (seen near the bifurcation of g₄ = −½, §3.2).
- **Shapes (B3).**
  - **g₄ = −3.** No threshold near the bifurcation (none at φ_h = 0.1 for λ = −½, −0.3). Every onset is a pair of
    high frequency, at 0.70–0.96 × the edge, and comes earlier with the hair. On φ_h = 1.3, §3.4 (E6) shows what it is
    for λ = −0.3 and −½: the edge of the failure region that near s = 0 is the corner cone.
  - **g₄ = −1.** No threshold at φ_h = 0.2 for λ = −½, −0.3. Until the low-frequency pair appears, the only onsets are
    high-frequency pairs near the edge (0.83–0.95 × the edge, \|Im μ\| 6–10). The low-frequency pair appears from
    φ_h = 1.0 (λ = −½, −0.3) or 1.5 (λ = −¾), on two saddles as an island.
  - **Stable branches.** g₄ = −½ and the second potential have a low-frequency pair (\|Im μ\| < 1 at the first
    saddle), with β\* falling from the bifurcation end. On the second potential it falls to a shallow minimum (0.5610 at
    φ_h = 1.3 for λ = −½, 0.5345 at φ_h = 0.8 for λ = −¾) and rises slightly, as on the supercritical branch (MT B2).
- **Islands (B4).** g₄ = −1 at φ_h = 1.0 (λ = −½: 0.5806–0.7713) and at φ_h = 1.5 (λ = −¾: 0.3422–0.6522). Each is one
  complex pair that crosses Re μ = 0 into the left half-plane and back out at nonzero frequency (1.74 → 0.41 and
  2.19 → 0.45), followed by a later onset near the edge (1.080 and 1.139).
- **The negative side (B5).** β < 0 fails at only 2 of 75 saddle-metric pairs, both at λ = −¾ near the bifurcation:
  - g₄ = −½ at φ_h = 0.1: −1.0661 against +0.8236;
  - second at φ_h = 0.2: −1.2394 against +0.7144.
  - On the stable branches the odd linear shift of §2.2 puts the negative side at −(β₀ + cφ_h), inside the scan only at
    λ = −¾ and small hair. On g₄ = −3 and −1 the near-edge onsets have no negative counterpart in the scan.

### 3.2 The bifurcation end (C1–C4)

**K for the second potential (C1).**

| λ | −0.26 | −0.3 | −0.4 | −0.5 | −0.6 | −0.75 | −0.9 |
|---|---|---|---|---|---|---|---|
| K₁₅(λ), r_b = 1.064984 | 0.4870 | 0.5115 | 0.5851 | 0.6835 | 0.8217 | 1.1797 | 2.0982 |
| K₁₀(λ), r_b = 0.800703 (MT) | 0.5232 | 0.5475 | 0.6194 | 0.7132 | 0.8404 | 1.1485 | 1.8226 |
| β₀ = √(1/K₁₅) at C = 1 | 1.4329 | 1.3982 | 1.3073 | 1.2096 | 1.1032 | 0.9207 | 0.6904 |
| W2 edge at C = 1 | 0.8832 | 0.9487 | 1.0954 | 1.2247 | 1.3416 | 1.5 | 1.6432 |

- The quadratic law holds to 10⁻¹¹, K does not depend on C, and the root is exact at N = 56. K₁₀ recomputed here
  agrees with MT's D1 to 10⁻⁴.
- K₁₅/K₁₀ = 0.93 … 1.15. The second potential's zero mode is less dressed at small −λ and more dressed at large −λ.
- At λ = −½, β₀ = 1.2096 lies just inside the edge (1.2247). At λ = −0.3 it lies beyond it.

**Small amplitude (C2, C3).** β\*(+) at φ_h = 0.02, 0.05, 0.1:

| potential | canonical | λ = −½: β₀; β\* | linear extrapolation | λ = −¾: β₀; β\* | linear extrapolation | (β\*(+) + \|β\*(−)\|)/2 at 0.02 (λ = −¾) |
|---|---|---|---|---|---|---|
| second (−15, 2) | 0 | 1.2096; 1.1792, 1.1362, 1.0707 | 1.2079 (−0.14 %) | 0.9207; 0.8950, 0.8588, 0.8040 | 0.9191 (−0.17 %) | 0.9212 (+0.06 %) |
| g₄ = −¼ | 0 | 1.1841; 1.1571, 1.1186, 1.0602 | 1.1827 (−0.12 %) | 0.9331; 0.9093, 0.8756, 0.8241 | 0.9318 (−0.14 %) | 0.9336 (+0.05 %) |
| g₄ = −½ | 0 | 1.1841; 1.1571, 1.1186, 1.0601 | 1.1827 (−0.12 %) | 0.9331; 0.9093, 0.8755, 0.8236 | 0.9319 (−0.13 %) | 0.9336 (+0.05 %) |
| g₄ = −1, −2, −3 | 1 | 1.1841; none | – | 0.9331; only 1.434–1.453 (\|Im μ\| 6.3, ≥ 0.95 × edge) | – | – |

- The crossing frequency vanishes like φ_h (e.g. 0.013, 0.034, 0.072 on g₄ = −½, λ = −½).
- At φ_h = 0.02 the thresholds on g₄ = −¼, −½ equal the supercritical ones of MT's D2 (1.1571, 0.9095) to the
  bisection tolerance. The O(φ_h) shift c does not depend on g₄; only the existence of the crossing does.
- The frequency does depend on g₄. At the crossing the sum of the two roots vanishes, so \|Im μ\| is the square root of
  their product, about √(\|h\|σ_eff)/\|c\| (§2.2). It falls as the tricritical point is approached (0.031
  supercritical, 0.018 g₄ = −¼, 0.013 g₄ = −½, at λ = −½, φ_h = 0.02) and vanishes where σ_eff changes sign.
- At λ = −0.3, β₀ lies beyond the edge on every potential, and there is no threshold near the bifurcation.

**Why there is none on g₄ ≤ −1 (C4).** At φ_h = 0.02, λ = −½, β = 0.9 … 1.02 β₀:

| β/β₀ | 0.9 | 0.95 | 0.98 | 1.0 | 1.02 |
|---|---|---|---|---|---|
| g₄ = −3: the two eigenvalues nearest 0 [norm] | −0.0053 [+], 0.2504 [−] | −0.0130 [+], 0.0937 [−] | 0.0300 [−], −0.0384 [+] | 0.0142 [−], −0.0786 [+] | 0.0085 [−], −0.1264 [+] |
| g₄ = −1 | −0.0004 [+], 0.2457 [−] | −0.0011 [+], 0.0820 [−] | 0.0060 [−], −0.0144 [+] | 0.0013 [−], −0.0656 [+] | 0.0007 [−], −0.1184 [+] |
| g₄ = −½ | 0.0008 [+], 0.2445 [−] | 0.0024 [+], 0.0785 [−] | −0.0041 ± 0.0128i | −0.0028 [−], −0.0615 [+] | −0.0014 [−], −0.1163 [+] |

- **g₄ = −3, −1.** Exactly one root has Re < 0, and it is real with positive norm, at every β. Below β₀ it is the hair
  mode, above β₀ the partner. The excess stays 0.
- **g₄ = −½.** Both roots cross together from 0.98 β₀ on: first as a complex pair, then as a real negative-norm mode
  with its partner.
- **The criterion on all 18 small-amplitude saddles.** The scalar block of the reduced canonical Hessian with r₊
  eliminated has a negative level iff the canonical count is 1. H_rr > 0 there, and Haynsworth holds. Lowest level at
  φ_h = 0.02: −0.00081 (g₄ = −3), −0.00043 (−2), −0.00006 (−1), +0.00013 (−½), +0.00022 (−¼), +0.00130 (second).
- The fixed-r₊ scalar levels (HW's `dressed_levels`) are positive on all 45 saddles. The subcritical instability needs
  the r₊ direction.

### 3.3 M2 and M1 against the engine (D1–D3)

| (λ = −½) | engine β\* | M2 | M1 |
|---|---|---|---|
| g₄ = −3, θ₁ > 0 (φ_h = 0.5, 0.8, 1.0) | 1.1610, 1.0946, 1.0523 | 1.1603, 1.0893, 1.0425 | none |
| g₄ = −3, θ₁ < 0 (φ_h = 1.05, 1.1, 1.3, 1.5, 2.0) | 1.0420, 1.0316, 0.9917, 0.9532, 0.8633 | 0.3611, 0.3461, 0.2973, 0.2634, 0.2246 | 0.4693, 0.4455, 0.3707, 0.3201, 0.2587 |
| g₄ = −1 (φ_h = 0.2, 0.5, 1.0, 1.5) | –, 1.1649, 0.5806, 0.4291 | 0.9250, 0.6691, 0.4646, 0.3908 | –, 1.1202, 0.6070, 0.4676 |
| g₄ = −½ (φ_h = 0.1, 0.5, 1.0) | 1.0601, 0.7892, 0.5589 | 1.0450, 0.6773, 0.4882 | –, 1.1360, 0.6383 |
| second (φ_h = 0.2, 0.5, 1.1, r₊ = 0.3) | 0.9615, 0.7546, 0.5731, 0.5817 | 0.9140, 0.6666, 0.5342, 0.5806 | –, 1.0285, 0.6382, 0.6282 |

- **The index (D1).** M2's mode index is n₋(S_p) = [σ₁ < 0]. It differs from the canonical count on:
  - the θ₁ < 0 saddles of the unstable branches (g₄ = −3 at φ_h ≥ 1.05, g₄ = −1, small g₄ = −1, −2);
  - the canonical-count-1 saddles of the second potential. There the extra negative mode is the turning-point
    (thermodynamic) mode, as on the supercritical branch, and M2 stays accurate.
- **The bound (D2).** Wherever the engine has a threshold M2 has one, at most 0.09 % above it (g₄ = −3, φ_h = 0.1 and
  second r₊ = 0.2, both at λ = −¾). To that accuracy M2 is a lower bound on all 75 saddle-metric pairs.
- **The accuracy (D2).**
  - On the stable branches and on g₄ = −3 with θ₁ > 0 M2 is within 17 % (−16.3 % … +0.1 %).
  - On the θ₁ < 0 saddles of the unstable branches it is 5–96 % low. The worst cases are g₄ = −3 at λ = −¾: 0.047–0.17
    against 1.05–1.22.
  - It flags two thresholds the engine does not have: g₄ = −1 at φ_h = 0.2 (λ = −½) and at φ_h = 0.5 (λ = −0.3).
  - On g₄ = −1 it improves with the hair (−5 … −16 % at φ_h = 1.5).
- **M1** lies 3–96 % above the engine on the stable branches and misses their small-hair thresholds, as on the
  supercritical branch (MT C1). On g₄ = −3 with θ₁ < 0 it lies far below the engine (0.12–0.56 against 0.69–1.22).
- **The bifurcation end (D3).** M2 crosses just below β₀ at φ_h = 0.02, 0.05 on g₄ = −¼, −½, −1, −2 (σ₁ > 0) and not
  on g₄ = −3 (σ₁ < 0). On g₄ = −1, −2 this is a false alarm (C3). M2 follows σ₁, the engine follows σ_eff, and they
  differ for −2.78 ≲ g₄ ≲ −0.84.

### 3.4 The corner with β ≠ 0 (E1–E6)

**The corner pencil (E1).** Lens edge ρ\*(b) (outer edge; at large b the excess near ρ → 0 is 4, 6, …):

| saddle (θ₁) | b_z | ρ\*(−0.25) | ρ\*(0) | ρ\*(0.5) | ρ\*(2) | ρ\*(8) | ρ\*(32) | κ\* | H₊₊ > 0 on |
|---|---|---|---|---|---|---|---|---|---|
| g₄ = −3, φ_h = 0.5 (+0.185) | +12.665 | – | – | – | – | – | 5.253 | 0.272 | – |
| g₄ = −3, φ_h = 1.05 (−0.024) | −0.449 | 0.342 | 0.772 | 1.632 | 4.211 | 14.53 | 55.80 | 1.720 | – |
| g₄ = −3, φ_h = 1.3 (−0.203) | −0.504 | 0.509 | 1.012 | 2.019 | 5.043 | 17.14 | 65.53 | 2.016 | – |
| g₄ = −3, φ_h = 2.0 (−1.112) | −0.566 | 0.762 | 1.385 | 2.646 | 6.450 | 21.70 | 82.69 | 2.542 | (−1.487, −1.128) |
| g₄ = −1, φ_h = 0.2 (−5.49) | −0.036 | – | 0.0111 | 0.192 | 0.738 | 2.921 | 11.65 | 0.364 | (−0.320, −0.044) |
| g₄ = −1, φ_h = 1.0 (−6.00) | −0.165 | – | 0.2145 | 0.980 | 3.329 | 12.74 | 50.40 | 1.569 | (−1.347, −0.203) |
| g₄ = −½, φ_h = 0.5 (−14.7) | −0.046 | – | 0.0296 | 0.458 | 1.771 | 7.028 | 28.05 | 0.876 | (−0.822, −0.051) |
| super, φ_h = 0.5 (+5.29) | +0.102 | – | – | 0.328 | 1.627 | 6.825 | 27.62 | 0.866 | (−0.945, +0.088) |
| super, φ_h = 1.0 (+5.06) | +0.204 | – | – | 0.391 | 2.580 | 11.38 | 46.60 | 1.467 | (−1.549, +0.173) |
| second, φ_h = 0.2 (+7.78) | +0.057 | – | – | 0.185 | 0.820 | 3.362 | 13.53 | 0.424 | (−0.471, +0.048) |
| second, φ_h = 1.1 (+7.31) | +0.327 | – | – | 0.281 | 2.993 | 13.92 | 57.64 | 1.822 | (−1.877, +0.269) |

- **Structure.** One b_z per saddle: no excess at any ρ ∈ [10⁻⁷, 10⁴] for b < b_z, and a lens ρ < ρ\*(b) for b > b_z.
  ρ\*(b) increases with b and grows like κ\* b at large b. At b = 0 it is EB's corner slope (to 10⁻⁶). N = 56 agrees
  to 10⁻¹¹.
- **Sign.** b_z < 0 exactly on the θ₁ < 0 saddles.
- **Reading, for φ̄ > 0.**
  - β > 0 widens the lens. On A_pp > 0 saddles it creates one once b > b_z = 0.06–0.33, i.e. for β ≳ (0.06–0.33) s.
  - β < 0 shrinks the lens and closes it at b_z (−0.04 … −0.57).
  - The θ₁ > 0 subcritical saddle is the most robust: it fails only for b > 12.7.

**The corner theorem with β = bs (E2).** The engine's C\*(s)/s at s = 5·10⁻⁴, 10⁻³, 2·10⁻³, extrapolated quadratically
to s = 0, equals ρ\*(b) to ≤ 9.4·10⁻⁶ on 10 cases:
- g₄ = −3 at b = −0.25, 0.5, 2;
- the supercritical saddle at b = 0.5, 1, 2;
- the second potential, g₄ = −½ and g₄ = −1 at b = 0.5 or 1;
- the θ₁ > 0 saddle at b = 16.

Where the corner pencil has no lens (b < b_z) the engine has none either.

**The definite-block bound (E3).** {H₊₊ > 0} is an interval below b_z on all 11 saddles: b_z − b₊ = 0.005–0.06, except
0.56 on g₄ = −3, φ_h = 2.0.
- On the A_pp > 0 saddles it contains b = 0. **The β ≠ 0 corner is provably safe for β/s ∈ (b₋, b₊) and fails for
  β/s > b_z**, a nearly sharp statement.
- On the lens saddles of g₄ = −1, −½ (and g₄ = −3, φ_h = 2.0) it proves that the lens is closed on a b-interval.
- It is empty where σ₁ < 0, and on g₄ = −3 at φ_h = 1.05 and 1.3.

**s ≪ β (E4).** At fixed κ = C/β the corner pencil tends, as b → ∞, to (A, [[0, X], [X, κP]]).
- Its excess at κ = 0.01, 0.05, 0.2, 1, 3 is, for example, 34, 14, 6, 2, 0 (g₄ = −3, φ_h = 1.3) and 20, 8, 4, 0, 0
  (super, φ_h = 0.5). It is 12–44 at κ = 0.01 on the 11 saddles, and N = 40 and 56 agree.
- The finite-b counts rise toward it (b = 10, 100, 10⁴).
- For β < 0 (b → −∞) it is 0.
- The engine at β = ±0.005, s = 2.5·10⁻⁴ and 5·10⁻⁴ agrees with the corner pencil at all 60 points: up to 6 complex
  pairs for β > 0, none for β < 0.
- **So for β > 0 the corner of the window fails on every hairy saddle, for C ≲ κ\*β, with an excess that grows as
  (s + C)/β → 0.** The window allows it: W2 needs only β² < 4s + (1+λ)C.

**The lens at fixed β (E5, g₄ = −3, φ_h = 1.3).**
- On a grid s = 2·10⁻⁴ … 0.08 × C = 10⁻⁶ … 0.1, the engine's excess equals the corner pencil's at (C/s, β/s) on
  397/400 corner cells (s ≤ 2·10⁻³). The other 3 lie within 15 % in C of a boundary between excess levels.
- **β > 0.** The lens touches the C axis at s → 0: at s = 2·10⁻⁴ it fails up to C between 4.6·10⁻³ and 10⁻²
  (β = 0.003) and between 10⁻² and 2.2·10⁻² (β = 0.01), i.e. C ≈ κ\*β with κ\* = 2.0, with excess up to 6 and 10.
- **β < 0.** The lens leaves the corner: nothing for s < \|β\|/\|b_z\| (≈ 2\|β\|). It survives only at s ≈ 0.01–0.05.
- **The far end is not the corner pencil's.** At β = 0.01, s = 0.046 the engine fails only for C ∈ [10⁻², 2·10⁻²]
  (lifted off the axis), while the corner pencil fails for all C ≤ 4.6·10⁻². At s = 0.08 nothing fails, whereas the
  corner pencil still does.

**The lens and the C = 1 threshold (E6, same saddle).** At every (s, β) the failing C form an initial segment of the
in-window range, up to C_up(β):

| s = 0.05 (< s\* = 0.057), β | −0.05 | −0.02 | 0 | 0.02 … 0.15 | 0.2 | 0.3 | 0.4 | 0.6 | 0.8 | 0.85 |
|---|---|---|---|---|---|---|---|---|---|---|
| C_up | – | 0.0035 | 0.026 | – | 0.026 | 0.125 | 0.276 | 0.410 | 0.906 | 1.0 |
| \|Im μ\| at C_up | | 26 | 13 | | 75 | 49 | 37 | 24 | 18 | 17 |

| s = 0.25 (> s\*), β | −0.3 | 0 | 0.6 | 0.8 | 0.9 | 0.95 | 1.05 |
|---|---|---|---|---|---|---|---|
| C_up | – | – | – | 0.410 | 0.609 | 0.609 | 1.0 |

- **The β = 0 lens is fragile near its far end.** It closes for small \|β\| of either sign (none at β = −0.05 or at
  β = 0.02 … 0.15). Mixing removes the C → 0 regime that sets s\*.
- **The β threshold is the same region's edge.** From β ≈ 0.2 a failure region attached to small C (and, once the
  window cuts in, to the W2 edge) grows with β. Its edge frequency falls continuously, ~1/s times an O(1) corner
  frequency. C = 1 fails from β ∈ (0.80, 0.85), and B1's threshold at λ = −0.3 is 0.806. At s = 0.25 C = 1 fails from
  (0.95, 1.05), and B1's λ = −½ threshold is 0.992.
- **The corner pencil (= M1) contains the engine's failing set on every row**, and is larger at 160 of the 540
  points. It is conservative on this saddle but exact only in the corner (D2: M1 0.47 against the engine's 0.81 at
  λ = −0.3).

## 4. The brief's four tasks

1. **Engine thresholds.** Done on 25 saddles × 3 metrics, both signs of β, N = 56 brackets (B1–B5).
   - On canonical-count-1 saddles the excess at every onset is one complex pair, and the canonical mode is carried
     across.
   - g₄ = −3 has no threshold near the bifurcation, only high-frequency onsets near the W2 edge.
   - g₄ = −1 has islands.
   - β > 0 is the binding sign for φ̄ > 0.
2. **Bifurcation end.**
   - K₁₅(λ) is computed (K₁₅(−½) = 0.6835, β₀ = 1.2096).
   - The second potential and the stable subcritical branches (g₄ = −¼, −½) approach β₀ to 0.2 %.
   - **The unstable subcritical branches (g₄ = −1, −2, −3) do not, and must not.** The bifurcation end is a Jordan
     unfolding whose roots have product ∝ σ_eff, and σ_eff < 0 iff the canonical count is 1 (A2, C4).
3. **M2 where A_pp has a negative level and θ₁ < 0.** It still bounds β\* from below, to 0.1 %. It approximates β\*
   only on the stable g₄ = −½ branch (within 17 %). On the unstable branches it is 5–96 % low, with false alarms and a
   spurious bifurcation end. The reason is that M2 follows σ₁ while the engine follows σ_eff; the York TT/r₊ sector
   that M2 drops keeps the hair level negative.
4. **The corner lens with β ≠ 0.**
   - The corner pencil (A, M ⊗ [[−1, b], [b, ρ]]) predicts the β = bs corner exactly (E2).
   - The lens grows with b > 0 and closes at b_z < 0. At fixed β > 0 it opens onto the C axis (C < κ\*β, a tower of
     pairs). At fixed β < 0 it leaves the corner.
   - Away from the corner (the far end, C = 1) the corner pencil is a conservative envelope, and the C = 1 threshold
     is the edge of the same failure region (E5, E6).

## 5. Verdict

- **The β threshold is not a property of the hair alone; it is a property of the branch's thermodynamics.**
  - On branches that are stable near the bifurcation (supercritical, second potential, g₄ = −¼, −½) the low-frequency
    Jordan pair sets β\*. It starts at β₀ = √(C/K(λ)) and falls with the hair.
  - On the unstable subcritical branches there is no bifurcation end, exactly: σ_eff < 0. The first failure comes
    from high-frequency pairs near the W2 edge, or (g₄ = −1, larger hair) from the low-frequency pair as an island.
- **The canonical count is never touched.** At every onset on canonical-count-1 saddles the canonical mode survives
  as a real negative mode of positive norm, and the excess is one complex pair.
- **M2 is a lower bound, not a criterion, on subcritical branches.** Its accuracy hinges on whether the (t, p) system
  has the sign of the full hair level: σ₁ against σ_eff.
- **The corner with β ≠ 0 is fragile for one sign of β on every saddle.**
  - EB's "A_pp > 0 ⇒ no failure near the corner" holds for β = 0, and more generally for β/s in the interval where
    H₊₊ > 0 (a theorem). It fails for β/s > b_z, with b_z = 0.06–0.33 on the supercritical and second-potential saddles
    sampled.
  - With the mirror saddle included, any β ≠ 0 metric fails in the corner of the window once s is small enough
    against \|β\| and C ≲ κ\*\|β\|.
- **The lens and the threshold are one region.** In the corner it is the cone ρ < ρ\*(β/s). Its β = 0 section is EB's
  lens, and its C = 1 section is the threshold of section B.

## 6. What this changes in the earlier notes

Nothing there was edited.
- **MT §7 (limits).** The subcritical and second-potential branches are now scanned (B). MT's next step 2 is answered
  (E5, E6).
- **MT §2.3 / §5 ("forwards iff β < β₀").** The zero-mode statement stands. Its visible consequence, a threshold
  β\* → β₀, exists only where σ_eff > 0, i.e. on branches that are thermodynamically stable near the bifurcation. On
  unstable subcritical branches the count stays canonical across β₀.
- **MT §3.4 and §5 (M2 "a model that works").** Add the condition: M2 works where σ₁ has the sign of σ_eff (the
  supercritical, second and stable subcritical branches, and g₄ = −3 with θ₁ > 0). On unstable subcritical saddles
  with θ₁ < 0 it is only a lower bound.
- **MT's β\* tables** are for β > 0 only. With the mirror symmetry they are the binding sign for φ̄ > 0 (B5). The
  β < 0 thresholds lie further out.
- **EB §2.4 (a) and §5 ("if A_pp > 0, no failure near the corner, for any ω").** True for β = 0 and for
  β/s ∈ (b₋, b₊). With trace–scalar mixing the corner fails on A_pp > 0 saddles for β/s > b_z (E1–E3), and for any
  β > 0 once s ≪ β (E4). The safe-region statements of EB §5 hold for β = 0 only.
- **EB §2.6 (the far end).** Near s\* the β = 0 lens is lifted off the C axis and closed by small \|β\| of either sign
  (E5, E6).

## 7. Limits

- **Sector and saddles.** l = 0, static, one cavity, quartic potentials. C = 1 for the thresholds; ω ≡ 1, K₀ = 1.
- **Thresholds.** Bisected to 2·10⁻⁴ after a 41-point scan. An island narrower than the scan step (~0.03) would be
  missed.
- **The corner theorem with β = bs** is verified to 10⁻⁵ (E2), not proved. It is the same singular-perturbation
  sketch as EB's §2.4.
- **The definite-block bound** is a theorem for the corner pencil, i.e. for the corner limit of the physical problem.
- **The tower for s ≪ β** is resolved only to the counts shown. Its growth as (s + C)/β → 0 is inferred from counts
  that rise with b and 1/κ and agree at N = 40 and 56.
- **σ_eff** is identified with the canonical count through Haynsworth. Its value on the slice is not computed directly;
  the r₊-eliminated canonical block is used as its proxy (C4).
- **High-frequency onsets near the W2 edge** (g₄ = −3, g₄ = −1 at small hair) are characterised on one saddle (E6) as
  the edge of the corner region at finite s. The other saddles are covered by the same reading, not by a separate scan.

## 8. Next steps

1. **The corner theorem with β = bs as a proof**, extending EB's singular-perturbation sketch. In the same vein, an
   analytic κ\* from the large-b limit pencil.
2. **A model with the r₊ direction.** Adding the thermodynamic (r₊) direction to M2 should repair it on the unstable
   subcritical branches (σ₁ → σ_eff).
3. **The far end with β ≠ 0.** Why mixing lifts the far end off the C axis, from EB's reduced pencil with β ≠ 0.
4. **J-weights with β ≠ 0** on the subcritical branches (MT next step 3).
5. **Optional, for the paper (not done here).** If the Einstein block-diagonal corner theorem is quoted, it should carry
   "β_E = 0" (or β_E/s inside the definite-block interval). The β threshold should be stated for the binding sign and
   with the branch's thermodynamics: β₀ only on stable branches.
