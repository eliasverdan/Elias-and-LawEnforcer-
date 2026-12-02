# The LMS matter rule on hairy saddles: Einstein–scalar black holes with a scalar profile in AdS cavities

*15 October 2026. The hairy follow-up to `../matter_window_ir_2026-10-15/NOTE.md` (constant-scalar saddles, the
infrared condition K_IR ≤ 0) and `../matter_window_2026-10-15/NOTE.md` (the per-wave window). Exploratory and not
refereed. Nothing outside this folder was changed. Nothing is committed.*

## Files and verification

| file | contents |
|---|---|
| `matter_window_hairy_checks.py` | one script with sections A (symbolic), B (background and thermodynamics), C (engine validation), D (the grid on the branch), E (the infrared criterion): `python matter_window_hairy_checks.py [A B C D E]` |
| `matter_window_hairy_checks_log.txt` | full run: **28/28 checks pass** (A 5, B 4, C 5, D 6, E 8), 638 s |

Each check carries a method tag:
- `[symbolic]`: sympy identities on a **general** static background: σ(r), V(r), φ̄(r) and the potential are
  arbitrary functions. Background equations are imposed by solving them for V′, σ′, φ̄″ and differentiating.
- `[numerical]`: Chebyshev collocation in r with Gauss–Legendre quadrature, as in the IR note's engine, now with the
  background read from a Chebyshev–Newton solution (N_bg = 80) by spectral interpolation. Tolerances are stated.
- `[numerical, sampled]`: the same, on a grid.

The engine is new code. The linearised field equations are obtained by ε-differentiation of the full nonlinear
Einstein–scalar equations (truncated-series arithmetic), for any F(φ), Z(φ), U(φ) and any static background. It
reproduces the IR note's engine on Schwarzschild–AdS to 10⁻¹⁰ (C1).

## Summary

| question | answer | where |
|---|---|---|
| The saddle | Einstein frame, V(φ) = 2Λ + m²φ²/2 + g₄φ⁴/4 with m² = −10, in LMS's cavity (r₀ = 3√(3/11), Λ = −3). The hair branches off Schwarzschild–AdS at **r_b = 0.800703393960**, where the lowest Dirichlet level of −□ equals −m² = 10. **g₄ = 1:** supercritical, followed down to r₊ = 0.1, horizon value φ_h up to 1.39 (strong backreaction at F₀ = 2). **g₄ = −3:** subcritical. Collocation residual ≤ 2.1·10⁻¹⁰; N_bg = 80 and 110 agree to 7·10⁻¹². | B1, B2 |
| The thermodynamic benchmark | The reduced canonical action I(r₊, φ(·)) = β_w E_BY − A/4G on the Hamiltonian-constraint surface, differentiated exactly. On Schwarzschild–AdS it gives the IR note's benchmark (specific heat + scalar Dirichlet operator). Every hairy saddle is a critical point of it (\|∇I\| ≤ 1.1·10⁻⁹). Supercritical branch: count 0 from the bifurcation to the **minimum of the wall temperature**, 1 beyond. The Hessian zero and the T_w minimum coincide to 5·10⁻⁸ in φ_h (Poincaré–Katz). Subcritical branch: count 1 throughout, C_wall < 0, a genuine negative mode. In all cases count = [C_wall < 0]. | B3, B4 |
| Engine | Expanded action = linearised equations modulo the background equations, symbolic on a general hairy background. The gauge directions (L_ξg, ξ·∇φ̄) are null directions. Jordan-frame and Einstein-frame computations of the J family agree on hairy saddles to 10⁻⁹. | A1, A2, C1–C3 |
| Outside the per-wave window | **Unbounded at every hairy saddle** (1775/1775 grid points), including counterexamples (a) and (b) of NOTE.md §2.8. λ = −1.2 fails everywhere (375/375). | D1, D1b, D5 |
| The index | For λ ≥ −½: n₋(Hess + wK) = N + (canonical count) at every point, whatever the metric, for w = 1 and 10. Inside the window the mode index #(+) − #(−) − n_W equals the canonical count everywhere, so **excess = n_W + 2·#(neg.-norm) + #(complex)**. The rule never under-counts. Unlike on constant-scalar saddles, the excess can be **odd**. | D3 |
| The thermodynamic zero mode | Exists for every metric at the turning point; on a hairy saddle it is a **mixed gravity–scalar mode** (\|p\|/\|h\| = 0.2–0.4). Positive norm for every named metric, (a), (b) and C < 0 included. Negative for a strongly mixed metric next to λ = −1, whose gauge block is nearly degenerate there: that metric reads the transition backwards. | C4 |
| The hair transition | At the bifurcation the hair zero mode of an Einstein block-diagonal metric is a pure Einstein-frame scalar with norm C∫u². The rule reads the transition forwards iff C > 0. | C5 |
| Inside the window | **651/845 grid points agree (77%)**, against 632/676 (93%) on constant-scalar saddles. Region I 484/675, region II 167/170. Disagreements: indefinite gauge block 30, C < 0 116, **C ≥ 0 with large trace–scalar mixing β_E 48 (new)**. | D4 |
| New: the gauge block | It now contains β and c, through β(ξ·∇φ̄)tr L_ξg + c(ξ·∇φ̄)². Pointwise its (trace, ξ·∇φ̄) part has determinant W1/n < 0, so positivity is not pointwise. It **turns indefinite inside the window** for strong mixing next to λ = −1 (β = 2, 3.5; λ = −0.9, −0.75), more often deeper in the branch. Each such point disagrees. | A3, E5 |
| New: the mixing threshold | At fixed C > 0, metrics with K_IR < 0 on every constant-scalar saddle with m_E² ≥ 0 over-count once β_E exceeds a **threshold that falls as the hair grows**. For C = 1, λ = −½ it falls from 1.11 at the bifurcation to 0.60. Deep in the branch it lies below the per-level prediction (0.91), and the line (1+λ)C = β_E² does not mark it either. | E3 |
| Local analogue of K_IR (question 4) | **None decides agreement.** The frozen K_IR(r) is neither necessary (258 in-window counterexamples) nor sufficient (22). The level-wise pencil with the hairy saddle's scalar levels gets the verdict right at 737/845 but errs in both directions. Unlike on constant-scalar saddles, it misses unstable pairs. Reason (exact, A4): on a hairy background the trace equation still closes in (t, p), but the scalar equation contains h^ab∇_a∇_bφ̄, which no (t, p) pencil carries. | E1, E2, A4 |
| Safe metrics | **Einstein block-diagonal metrics with C > 0** (β_E = 0, any λ from −0.95 to −0.26, any J-weight ω) agree at all 19 saddles of both branches, with one corner exception: λ = −0.3, C ≤ 0.02 (and λ = −0.26, C = 0.005) on the deepest subcritical saddle. So do the isotropic points, NOTE (c) and M1.10d, and the same families on a second potential. | D5, E4, E7 |
| J | On a hairy saddle J enters through more than (β_E, C, K₀): the Jordan metric pulls back to ω(r)[G_λ + 2β_E p tr h + C p²] with ω = (F₀/F(φ̄))². Setting ω = 1 changes the count at 79 of 610 in-window J ≠ 0 points. | A5, C3, E6 |

---

## 1. Setup

- **Theory (Einstein frame).** S_E = ∫√g[−F₀R/2 + (∂φ)²/2 + V(φ)] − ∮√γ F₀K, with F₀ = 2 (1/16πG = 1), Λ = −3 (ℓ = 1) and
  V = 2Λ + m²φ²/2 + g₄φ⁴/4.
  - Main potential: m² = −10, with g₄ = +1 (supercritical) and g₄ = −3 (subcritical).
  - Second potential: m² = −15, g₄ = 2 (E7).
- **Saddles.**
  - Metric ds² = σ²V dτ² + dr²/V + r²dΩ², with V = 1 − 2m/r.
  - Equations: m′ = (r²/4)(Vφ′²/2 + V(φ)), (ln σ)′ = rφ′²/4, and (r²Vφ′)′ + (ln σ)′r²Vφ′ = r²V′(φ).
  - Boundary data: φ(r₀) = 0, σ(r₀) = 1, m(r₊) = r₊/2, regular at the horizon.
  - Solved by Chebyshev–Newton collocation in a fixed coordinate, with r₊ an unknown when the branch is parametrised by
    φ_h = φ(r₊).
- **Ensemble.** As in the IR note: LMS's canonical ensemble in the cavity r₀ = 3√(3/11). Dirichlet data are the
  induced metric and the scalar's wall value. A conical-defect-free horizon gives a = b at r₊.
- **Sector.** Static l = 0: h = a g_ττ dτ² + b g_rr dr² + c r²dΩ², and p.
- **Metric (the J family, A5).**
  - Jordan frame of the exponential coupling F = F₀e^{−2Jφ/F₀}, Z = Z₀F/F₀, U = (F/F₀)²V(√K₀ φ). At φ = 0 this is the
    IR note's parametrisation: J = −F′/2, Z₀ = 1, K₀ = 1 + 3J².
  - The Einstein frame is then minimally coupled with constant K₀, so the hairy branch is J-independent in canonical
    variables.
  - The Jordan metric G = G_λ(h, h) + 2βp tr h + cp² pulls back to **ω(r)[G_λ + 2β_E p tr h + C p²]**. Here (β_E, C)
    are the constant-scalar Einstein data of the IR note and ω = (F₀/F(φ̄))² = e^{2Jφ̄}.
  - Einstein-frame metrics (β_E, C) given directly (E3, E4) have ω = 1 and K₀ = 1.
- **Rule.** As in the IR note.
  - Physical modes are the eigenvalues of (Hess + wK, N) that do not move with w.
  - K = ∫|P†v|², with P†v = −2∇^a(ω(h_ab + (λt + β_E p)g_ab)) + ω(β_E t + C p)∇_bφ̄. The last term is new: the hairy
    gauge tilt.
  - LMS's wall condition P†v = 0.
  - The count is #(Re μ < 0).
- **Canonical count (the thermodynamic benchmark).** The negative directions of the reduced action on the
  Hamiltonian-constraint surface (Whiting–York form):

  I(r₊, φ(·)) = −16πβ_w r₀ √(1 − 2m(r₀)/r₀) − 16π²r₊²,
  m(r₀) = μ(r₊)r₊/2 + ∫ μ (r²/4)(Vφ′²/2 + V(φ)) dr,  μ(r) = exp(−∫_r^{r₀} sφ′²/4 ds).

  - The constraint is linear in m, so this is an explicit functional of (r₊, φ(·)) with φ(r₀) = 0.
  - Its critical points are exactly the static saddles: ∂I/∂φ = 0 is the scalar equation with lapse σ ∝ μ, and
    ∂I/∂r₊ = 0 fixes β_w to the Hawking temperature.
  - Its Hessian is computed exactly by second-order forward jets, on the degree-N interpolant of φ with over-integration.
  - On Schwarzschild–AdS it reduces to (specific heat) ⊕ (scalar Dirichlet operator), the IR note's benchmark (B3).

## 2. Exact structure on hairy saddles

### 2.1 Gauge directions and the gauge block (A2, A3)

- For ξ = Ξ(r)dr the gauge direction is (L_ξg, ξ·∇φ̄):
  (a, b, c, p) = ((σ²V)′Ξ/σ², 2VΞ′ + V′Ξ, 2VΞ/r, VΞφ̄′).
- The linearised equations vanish on it modulo the background equations (A2). So Hess(gauge, ·) = 0 and the rule's
  physical/gauge split carries over.
- The gauge block is no longer matter-free:

  G(L_ξg, ξ·∇φ̄) = ω[|L_ξg|² + λ(tr L_ξg)² + 2β(ξ·∇φ̄) tr L_ξg + c(ξ·∇φ̄)²].

  Every β, c term carries φ̄′ (A3).
- Pointwise, with T = tr L_ξg and s = ξ·∇φ̄, G = |traceless part|² + Q(T, s), and det Q = W1/n.
  - Inside the window det Q < 0, so Q is indefinite. Positivity of the gauge block rests on the derivative terms and
    is not a pointwise property.
  - For longitudinal waves the (T, s) form is [[1+λ, β],[β, c]] (in Einstein variables: β_E, C).
  - At low momentum on a strongly hairy saddle, s is not controlled by T, and the block can turn indefinite.

### 2.2 The trace lemma and the absence of a per-level pencil (A4)

On any static Einstein-frame Einstein–scalar background (Z constant),

  g^ab δE_ab = ((n−2)F₀/4)[□t − ∇^a∇^b h_ab + κ(r) t] + ((n−2)/2) Z ∇φ̄·∇p + (n/2) U′(φ̄) p,  κ(r) = 2U(φ̄)/((n−2)F₀).

- The h(∇φ̄, ∇φ̄) terms of the curvature and of the stress tensor cancel.
- With the physical-mode gauge condition and a constant Einstein-frame metric, ∇∇h is a function of (t, p). So
  **the trace equation still closes in (t, p).**
- The scalar equation does not close:

  δE_φ = −Z□p + U″p + Z(div h − ½∇t)·∇φ̄ + **Z h^ab∇_a∇_bφ̄**.

  In the l = 0 sector the last term has coefficients on (a, b, c) that are not proportional to (1, 1, 2).
- So the closed (t, p) system of the IR note (its A5), and with it the per-level pencil, does not exist on a hairy
  saddle. The background gradient couples the scalar to the non-trace components of h. This is the structural reason
  §4 finds no local analogue of K_IR.

### 2.3 The index (D3)

- Write V = slice ⊕ gauge. Then Hess + wK = Hess|slice ⊕ w|P†Pξ|². The second block is ≥ 0 whatever the sign of
  G|gauge.
- So n₋(Hess + wK) = n₋(Hess on V/gauge) is metric- and w-independent whenever G|gauge is nondegenerate, including
  when it is indefinite.
- Combined with Haynsworth (inertia(N) = inertia(G|gauge) + inertia(R)), the mode index is
  #(+) − #(−) − n_W = (canonical count) + N − n₋(N).
- So inside the window the rule's excess over the canonical count is

  excess = n_W + 2·#(negative-norm unstable) + #(unstable complex).

  It is ≥ 0, and odd exactly when n_W is odd. On constant-scalar saddles n_W = 0 inside the window, so the excess was
  always even (IR note §2.4).

## 3. Results

### 3.1 The branches and their thermodynamics (B1–B4)

- Bifurcation: L₁(r_b) = 9.999999999999 (collocation) and 10.0000000000 (IR engine, Galerkin). T_b = 0.17963907.

| supercritical (g₄ = 1) | φ_h = 0.1 | 0.5 | 0.9 | 1.1 | 1.142 | 1.2 | 1.3 | r₊ = 0.3 | 0.1 |
|---|---|---|---|---|---|---|---|---|---|
| r₊ | 0.798 | 0.735 | 0.594 | 0.494 | 0.4698 | 0.434 | 0.361 | 0.3 (φ_h 1.36) | 0.1 (φ_h 1.26) |
| T_wall | 0.17954 | 0.17718 | 0.17227 | 0.17017 | **0.170056 (min)** | 0.17035 | 0.17362 | 0.1814 | 0.382 |
| canonical count | 0 | 0 | 0 | 0 | 0 → 1 | 1 | 1 | 1 | 1 |

- E_BY decreases monotonically along the branch, so C_wall = dE_BY/dT_wall changes sign exactly at the T_w minimum.
  The lowest eigenvalue of the reduced Hessian vanishes at φ_h = 1.142161040, against 1.142160986 for the T_w minimum.
- The subcritical branch (g₄ = −3) has T_w rising from 0.17976 at φ_h = 0.1 to 0.1962 at φ_h = 1.3. It has
  C_wall < 0 and canonical count 1 at every point. Its saddles carry a genuine scalar–gravity negative mode.

### 3.2 Validation (A1, C1–C3)

| check | result |
|---|---|
| A1 | Euler–Lagrange derivatives of the directly expanded second-order action = linearised equations, modulo the background equations, on a general hairy background (8 s of sympy). The first-order variation vanishes on shell. |
| C1 | Schwarzschild–AdS (φ̄ = 0): new engine = IR engine, J ≠ 0 included, to ≤ 8·10⁻¹¹. |
| C2 | Hairy saddle φ_h = 1.2: the lowest 6 eigenvalues agree for N = 36, 48, 60 and for N_bg = 80, 110, to ≤ 6·10⁻¹¹. |
| C3 | Jordan-frame engine (independent linearisation with F = F₀e^{−2Jφ/F₀} and the conformally related background) = Einstein-frame engine with the pulled-back weight ω, to ≤ 10⁻⁹. Counts and n_W identical. |

### 3.3 Outside the per-wave window (D1, D1b, D5)

- For λ > −1, strictly outside the window, the count exceeds the canonical count by more than 2 and grows with N at
  every hairy saddle: 1775/1775 grid points.
- The counterexamples (a) λ = −½, β = 2, c = 1, J = 0 and (b) λ = 0, β = 0, c = −1, J = ½ give 43–52 unstable modes at
  N = 40 on every one of the 19 saddles.
- For λ = −1.2 the gauge block has n_W ~ N, and the count is wrong at 375/375 points.
- **NOTE.md's prediction ("should disagree with thermodynamics on every saddle") holds on hairy saddles too.**

### 3.4 Index (D3)

- For λ ≥ −½: n₋(Hess + wK) = N + (canonical count) at **1875/1875** grid points (all metrics, inside or outside the
  window, w = 1 and 10, N = 36 and 48). With n₋(N) = N this gives Δ_I = canonical count (1485/1485).
- For λ = −0.75 and −0.9 the gauge operator's principal coefficient 1 + λ is small. There the discrete inertia is
  fragile at 83/750 points: one lower at w = 10, or with an eigenvalue of Hess + wK two orders of magnitude below
  its neighbours (numerically null).
  - The physical counts are converged at all of these points.
  - The mode index still equals the canonical count there.
- Inside the window the mode index equals the canonical count at **845/845** points, and the bookkeeping of §2.3 holds
  at 845/845.

### 3.5 The two zero modes (C4, C5)

- **Thermodynamic mode** (turning point, φ_h = 1.1421610).
  - Every metric has a physical eigenvalue with \|μ\| ≤ 10⁻⁹.
  - It is a mixed mode, \|p\|/\|h\| = 0.2–0.4 (the constant-scalar zero mode had p = 0).
  - Its norm is positive for all nine named metrics. These include the C < 0 metrics and the out-of-window
    counterexamples, so the rule reads the thermodynamic transition forwards, as in the IR note.
  - Exception: λ = −0.9, β = 2, c = −0.25, J = ½ (β_E = 0.7, C = 5.15) has a **negative-norm** zero mode. Its gauge
    block is still positive at the turning point but nearly degenerate (lowest gauge eigenvalue 0.33, against 21–96
    for the named metrics). It turns indefinite just past the turning point (n_W = 1 at φ_h = 1.2). Near that degeneration
    the Schur complement R acquires a large negative direction, and the zero mode's slice norm flips.
- **Hair mode** (bifurcation). For β_E = 0 the zero mode is a pure Einstein-frame scalar lying in the slice, with norm
  C∫ωu². So the rule reads the hair transition forwards for C > 0 and backwards for C < 0. This is checked for
  C = 1, 0.3, 5, −0.5, −3.

### 3.6 Inside the window: the grid (D4)

- The grid is NOTE.md's M1.8 grid (as in the IR note), on five saddles:
  - supercritical φ_h = 0.5 (count 0), 1.0 (0), 1.2 (1), and r₊ = 0.3 (1);
  - subcritical φ_h = 0.9 (1).
- 169 metrics are in the window (the window is pointwise algebra, so the same at every saddle).

| | agree |
|---|---|
| all in-window points | 651/845 (77%) |
| per saddle | 130, 124, 126, 124, 147 of 169 |
| region I / region II | 484/675 / 167/170 |
| C ≥ 0 (K_IR ≤ 0 for m_E² ≥ 0) / C < 0 | 607/685 / 44/160 |
| β_E = 0 (Einstein block-diagonal, in the grid: J = β = 0, c > 0) | 60/60 |
| metrics agreeing at all five saddles | 119/169 |

- The disagreements are all over-counts. They come in three kinds:
  1. **n_W > 0** (30 points). All have Jordan β = 2 or 3.5, with λ = −0.9 or −0.75 and J = ½. The excess has the parity
     of n_W, e.g. rule 1 against canonical 0 with n_W = 1.
  2. **C < 0** (116 points). This is the constant-scalar infrared failure (K_IR > 0 for m_E² ≥ 0).
  3. **C ≥ 0 with large β_E** (48 points), new. These metrics pass every constant-scalar test.
- One metric next to the W2 = 0 edge (λ = −0.75, β = ⅓, c = 9, J = −2: W2 = −0.56, C = −28) has an infrared
  instability reaching high levels. Its count is 47 or 53 on the deep saddles, settled from N = 48 to 90 (D2). On the
  constant-scalar saddle it was 17.

### 3.7 Named metrics along both branches (D5)

Columns: supercritical φ_h = 0.1, 0.3, 0.5, 0.7, 0.9, 1.0, 1.1, 1.2, 1.3, then r₊ = 0.3, 0.2, 0.1; then subcritical
φ_h = 0.1, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3.

| metric | counts | |
|---|---|---|
| canonical count | 0 0 0 0 0 0 0 1 1 1 1 1 · 1 1 1 1 1 1 1 | |
| pure gravity + decoupled scalar (β_E = 0, C = 1) | 0 0 0 0 0 0 0 1 1 1 1 1 · 1 1 1 1 1 1 1 | agrees |
| isotropic point, J = ½ (β_E = 0, C = 3.5) | same | agrees |
| Einstein block-diagonal, J = 1, c_E = 1 | same | agrees |
| region II: NOTE (c) (β_E = 1, C = 3) | same | agrees |
| region II: M1.10d λ = ½ (β_E = 6, C = 37) | same | agrees |
| Jordan block-diagonal, J = 1, c = 1 (C = −3) | 2 2 2 2 0 0 0 1 1 1 1 1 · 1 1 1 1 1 1 1 | over-counts near the bifurcation |
| Jordan block-diagonal, J = 1, c = 0.1 (C = −3.9) | 4 4 2 2 2 2 2 3 3 3 3 3 · 3 3 1 1 1 1 1 | over-counts |
| NOTE (a), (b) [outside] | 43–52 everywhere | unbounded |

- For the first three metrics, K_IR at the trivial saddle of this theory (m_E² = −10) is positive: 28, 28 and 148.
- They nevertheless agree. As in the IR note's E5, a tachyonic level is counted correctly, and the per-level condition
  applies only above −m².

### 3.8 The mixing threshold (E3, E3b)

These are Einstein-frame metrics with constant C > 0, so K_IR = (n−2)F₀Cκ < 0 on every constant-scalar AdS saddle
with m_E² ≥ 0. The scan runs over β_E (15 values up to 0.98 times the W2 = 0 edge) on the 12 supercritical saddles. The
table gives the first β_E with an excess.

| (λ, C) | W2 = 0 at | (1+λ)C = β_E² at | per-level threshold at the bifurcation | observed threshold along the branch (φ_h = 0.1 … r₊ = 0.1) |
|---|---|---|---|---|
| (−½, 1) | 1.22 | 0.71 | 0.91 | 1.11, 0.94, 0.86, 0.69, 0.69, 0.60, …, 0.60 |
| (−0.3, 1) | 0.95 | 0.84 | none | –, –, 0.93, 0.80, 0.66, 0.66, 0.60, …, 0.60 |
| (−0.75, 1) | 1.50 | 0.50 | 0.75 | 0.84, 0.73, 0.63, …, 0.63, 0.53 |
| (−½, 4) | 1.73 | 1.41 | none | none until r₊ = 0.3, then 1.70 |

- The excess is always even, and comes from complex pairs crossing Re μ = 0.
- The threshold only falls along the branch: as the hair grows, smaller mixing suffices.
- Near the bifurcation the per-level model is conservative, as in the IR note.
- Deep in the branch the true threshold lies **below** the per-level one, so the model is non-conservative there.
- The line (1+λ)C = β_E², the longitudinal gauge-block condition of §2.1, does not mark the threshold either. The deep
  threshold lies below it for λ = −½ and −0.3, and above it for λ = −0.75.
- **Region II** (E3b), with strong mixing required by the window:
  - λ = 0, β_E = 1, 2 < C < 4: agree everywhere (this is NOTE (c)'s line).
  - λ = ½, β_E = 3, 8 < C < 12: agree everywhere.
  - λ = −0.2, β_E = ½: only the metric next to the W2 = 0 edge (C = 0.61) fails, from φ_h = 0.7 on, with excess
    growing to 8.

### 3.9 Safe families, their limit, and a second potential (E4, E7)

- **E4.** 28 metrics × 19 saddles (both branches):
  - Einstein block-diagonal (β_E = 0) for λ ∈ {−0.95, −0.75, −0.5, −0.3, −0.26} × C ∈ {0.02, 0.3, 1, 5};
  - the isotropic points for J = ½, 1, −2, with their ω;
  - Einstein block-diagonal C = 0.3 with the ω of J = ½, 1, −2;
  - NOTE (c) and M1.10d.

  All agree, with a positive gauge block, **except λ = −0.3, C = 0.02 at the deepest subcritical saddle** (count 3
  against 1). A corner scan at that saddle locates the exception:
  - it fails for λ = −0.3 with C ≤ 0.02 and for λ = −0.26 with C = 0.005;
  - it agrees for λ ≤ −0.5 down to C = 0.005.

  The failure is a complex pair at −0.25 ± 10i, converged in N. This is the corner where both the conformal mode's
  norm \|1+nλ\| and the scalar's norm C are small, so the metric's (t, p) block is nearly degenerate compared with the
  hair coupling. **No family is safe unconditionally.**
- **E7. Second potential** (m² = −15, g₄ = 2): r_b = 1.064984, nine saddles down to r₊ = 0.2. The canonical count is 0
  until a turning point between r₊ = 0.45 and 0.3, then 1.
  - Four safe-family metrics agree everywhere.
  - λ = −½, β_E = 0.9, C = 1 over-counts by 2 from the second saddle on.
  - NOTE (a) is unbounded (excess 58–64).

### 3.10 The gauge block and the role of J (E5, E6)

- **E5.** Inside the window, n_W > 0 occurs at 30 points, all with Jordan \|β\| ≥ 2 next to λ = −1. Over all λ > −1
  points the per-saddle numbers are 1, 19, 27, 32 and 16, growing with the hair. Every such point disagrees, with
  excess ≥ n_W and of its parity.
- **E6.** For the J family, replacing ω = (F₀/F(φ̄))² by 1 (same β_E, C, K₀) changes the count at 79/610 in-window
  J ≠ 0 points. On constant-scalar saddles the Jordan and Einstein descriptions were the same rule (IR note A3). On
  hairy saddles they are different rules: the overall conformal weight of the metric matters.

## 4. The two questions

### 4.1 Does K_IR ≤ 0 have a local analogue?

**No local criterion decides agreement on hairy saddles.**

- **Pointwise (E1).** The frozen-coefficient K_IR(r) = (n−2)F₀Cκ(r) + 4(1+nλ)K₀V″(φ̄(r)) fails both ways.
  - Not necessary. The hairy scalar is tachyonic near the wall (V″ = −10 there), which makes K_IR(r) > 0 for every
    region-I metric with small C. The Einstein block-diagonal C = 0.5 metric has max K_IR = 34 and agrees everywhere.
    There are 258 such in-window points.
  - Not sufficient. 22 in-window points have K_IR(r) < 0 everywhere and over-count. Example: λ = −0.3, β_E = 0.6,
    C = 1 has max K_IR = −4 and count 3 against canonical 1 at r₊ = 0.3.
  - The tachyon-corrected Q(r) = K_IR(r) + max(0, −V″)·W2 fails both ways too (81 and 55 points). Q(r) is the
    per-level condition at the lowest stable level.
- **Level-wise (E2).** The per-level pencil of the IR note can be fed the hairy saddle's data:
  - the bare or constraint-dressed scalar levels ν_j;
  - the level averages L_j = ⟨−□⟩_j and κ_j;
  - plus n_W.

  It gets the verdict right at 737/845 points and the exact count at 647/845. It errs in both directions: the rule is
  above it at 147 points (57 of them predicted to agree) and below it at 51. On constant-scalar saddles the same model
  was exact at 669/676 and never below the rule.
  - Near the bifurcation it is the IR note's per-level model at the soft level and is conservative.
  - Deep in the branch it misses the gradient-driven pairs.
- **Why (A4).** The per-level pencil rests on the closed (t, p) system. On a hairy saddle the trace equation still
  closes, but the scalar equation picks up h^ab∇_a∇_bφ̄. This couples the scalar to the non-trace components of h with
  strength ∝ φ̄′, φ̄″, and no per-level or pointwise 2 × 2 data can carry it.
- **What replaces it (E3).** A threshold in the trace–scalar mixing β_E. It depends on the saddle and falls as the hair
  grows. Agreement with thermodynamics is therefore a property of the (metric, saddle) pair even for metrics that pass
  every constant-scalar test (K_IR ≤ 0). The IR note's E6 found the same saddle-dependence only for K_IR > 0.

### 4.2 Does the index identity survive a matter-dependent gauge block?

**Yes. What changes is the bookkeeping.**

- n₋(Hess + wK) is the gauge-invariant count whatever the sign of the gauge block (§2.3).
- Numerically it equals N + (canonical count) at every point with λ ≥ −½ (1875/1875). It is discretisation-fragile only
  where 1 + λ is small (λ = −0.75, −0.9).
- So Δ_I = n₋(Hess + wK) − n₋(N) is the canonical count whenever G has one negative direction per point, inside or
  outside the window.
- The new element is n_W. An indefinite gauge block enters the physical count additively:
  excess = n_W + 2·#(negative-norm unstable) + #(complex).
  - So inside the window the rule can now miscount by an **odd** number (D4, E5).
  - A near-degenerate gauge block can flip the norm of the thermodynamic zero mode (C4).

## 5. Verdict on the corrected conjecture, on hairy saddles

- **The UV half holds.** Outside the per-wave window the count is unbounded on every hairy saddle, including (a)
  and (b).
- **The canonical count is never missed.** The rule never under-counts (§2.3). For every metric with a positive,
  well-conditioned gauge block, the thermodynamic zero mode has positive norm.
- **The infrared half needs more than K_IR ≤ 0.** The constant-scalar statement was: W1, W2, λ > −1 and K_IR ≤ 0
  suffice in any cavity. It does not carry over to hairy saddles. Three new failure modes appear inside the window, all
  invisible on constant-scalar saddles:
  1. a matter-dependent gauge block that turns indefinite, giving odd excesses;
  2. gradient-driven pairs above a mixing threshold β_E*(saddle) that falls with the hair;
  3. the conformal weight ω (the J of the Jordan frame) changing counts.
- **What does survive.** The Einstein-frame block-diagonal metrics with positive scalar norm agree everywhere tested,
  except a corner where both \|1+nλ\| and C are small (≤ 0.02 at λ = −0.3). This is G = ω[G_λ ⊕ C dφ_E²] with
  β_E = 0, C > 0, the isotropic (frame-covariant) point among them. Their pull-back to the Jordan frame is NOTE.md's
  "Einstein block-diagonal" family.
  - In the language of NOTE.md §6 ("the negative direction is gravitational"), the robust version on hairy saddles is:
    **the metric's negative direction is the Einstein-frame conformal mode, with no admixture of the Einstein-frame
    scalar** (β_E = 0).
  - Admixture is tolerated per wave (W2), and at zero momentum on constant-scalar saddles (K_IR). On hairy saddles it
    is tolerated only below a saddle-dependent bound.
  - Region-II metrics with strong mixing (NOTE (c), M1.10d) also survive, except next to W2 = 0.
- This is an empirical statement on two branches of one theory and a second potential, l = 0. No proof is offered.

## 6. What this changes in the earlier notes

Nothing there was edited.
- **IR note §4, "W1, W2, λ > −1 and K_IR ≤ 0 together guarantee per-level stability at every level, in any cavity".**
  - This is right for constant-scalar saddles.
  - On hairy saddles it is not sufficient: §3.6 kinds 1 and 3, and §3.8.
  - The per-level model's "conservative in every comparison" also fails there (E2).
- **IR note §6 "Saddles"** anticipated the two new ingredients, h–p coupling at low momentum and a matter-dependent
  gauge block. Both turn out to matter.
- **IR note §2.1, "the coupling J, the metric (λ, β, c) and Z enter the rule only through (λ, β_E, C, K₀) and m_E²".**
  This is specific to constant-scalar saddles. On hairy saddles the weight ω(r) = (F₀/F(φ̄))² enters too (E6).
- **NOTE.md §2.6, the Einstein block-diagonal family.** This is the family that survives on hairy saddles, apart from
  the small-norm corner of §3.9.
- **NOTE.md §2.8, the counterexamples.** (a) and (b) are confirmed on hairy saddles.

## 7. Limits

- **Sector.** l = 0, static, as in LMS and the IR note. The l ≥ 1 sectors are not computed.
- **Saddles.** One cavity (r₀ = 3√(3/11)) and one theory family: a quartic potential with m² = −10 on two branches,
  plus m² = −15. No designer-gravity or global-AdS hair, and no boson stars.
- **The thermodynamic benchmark.** It is the reduced action on the Hamiltonian-constraint surface, the Whiting–York
  form extended to a scalar. Four checks support it:
  - its trivial-saddle limit (B3);
  - the criticality of every hairy saddle (B3);
  - the turning-point theorem (B4);
  - the gauge-invariant count n₋(Hess + wK) = N + (canonical count) for λ ≥ −½ (D3).

  No independent derivation of its equivalence with the full Euclidean path-integral count is given here.
- **Discretisation.** The physical counts are converged in N: N = 36 against 48 at every grid point, plus the N = 90
  check of D2. The discrete inertia of Hess + wK is fragile for λ near −1 (§3.4).
- **Thresholds.** The β_E thresholds of E3 are resolved only to the scan step (~0.08).
- **Region II** is sampled on three lines only.

## 8. Next steps

1. **A structural explanation of the β_E = 0 family.** Show that Einstein-frame block-diagonal metrics with C > 0
   agree on every Einstein–scalar saddle, or find the condition on the corner (\|1+nλ\| and C small relative to the hair).
   Candidate route: a homotopy in the hair amplitude, since counts change only through zero modes, which are
   metric-independent, or through complex pairs crossing Re μ = 0.
2. **The l = 1 sector on hairy saddles.** It contains the gradient-driven couplings at the next order.
3. **Designer-gravity hair in global AdS.** The brief's alternative. It tests whether the mixing threshold depends on
   the cavity.
4. **RN–AdS, grand canonical.** This is next-step 2 of the IR note.
5. **Optional, for the paper (not done here).** One sentence noting that on hairy saddles only the Einstein-frame
   block-diagonal metrics were found to agree with thermodynamics robustly. This would sit beside the IR remark on
   K_IR.
