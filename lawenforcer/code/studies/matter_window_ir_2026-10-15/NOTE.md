# The LMS matter rule on actual saddles: Einstein–scalar black holes in AdS cavities

*15 October 2026. The infrared follow-up to `../matter_window_2026-10-15/NOTE.md` (Theorem M and the Einstein–scalar
window, which are statements about the principal symbol). Exploratory and not refereed. Nothing outside this folder
was changed. Nothing is committed.*

## Files and verification

| file | contents |
|---|---|
| `matter_window_ir_checks.py` | one script with sections A (symbolic), B (validation), C (the thermodynamic mode), D (the grid), E (the infrared criterion): `python matter_window_ir_checks.py [A B C D E]` |
| `matter_window_ir_checks_log.txt` | full run: **26/26 checks pass** (A 6, B 6, C 2, D 6, E 6), 417 s |

Each check carries a method tag:
- `[symbolic]`: sympy identities, on the on-shell Schwarzschild–AdS₄ background with symbolic ℓ and mass.
- `[exact]`: exact algebraic evaluation (the thermodynamic transition).
- `[numerical]`: Chebyshev collocation in r, with Gauss–Legendre quadrature of the quadratic forms. This is the
  engine of `../lms_positive_lambda_2026-10-15/` with the scalar added. Tolerances are stated. The low spectra agree to
  10⁻¹¹ between N = 32, 44 and 56 (B5).
- `[numerical, sampled]`: the same, on a grid.

Sources: Liu–Marolf–Santos 2310.08555 (LMS), §§2–4 and App. A, read from the arXiv TeX.

## Summary

| question | answer | where |
|---|---|---|
| The saddle | A constant φ₀ is a saddle iff it extremises the **Einstein-frame potential U F^(−n/(n−2))**, not U itself. The brief's "extremum of U" holds only for J = 0 or Λ = 0. The background is Schwarzschild–AdS with 1/16πG = F₀/2 and Λ = U₀/F₀. | A2 |
| Frame reduction | **Exact, beyond the symbol.** The Jordan-frame problem is congruent to pure-gravity LMS plus a decoupled scalar (kinetic term K₀, mass m_E²). The two are coupled **only through the metric**: its trace–scalar mixing β_E = (1+nλ)δ and its scalar entry C. | A3, B3, B4 |
| NOTE.md §2.8 counterexamples (a), (b) | **Disagree with thermodynamics on every saddle, as predicted.** The count is unbounded: it grows linearly with N. The same holds at every grid point strictly outside the per-wave window with λ > −1. | D1 |
| The thermodynamic mode | **Universal.** At the transition every metric, inside or outside the window, has the pure-gravity zero mode: zero scalar component, positive norm. The rule therefore reads the transition in the thermodynamic direction for every metric. Away from the transition its eigenvalue moves by < 2% between the in-window named metrics. | C1, C2 |
| Index | n₋(Hess + wK) = N + (thermodynamic count) at every grid point, whatever the metric. So Δ_I equals the thermodynamic count exactly when the metric has one negative direction per point. Inside the window the rule **can only over-count, and only by pairs**. | D3 |
| Inside the per-wave window | **The rule does not always agree with thermodynamics.** It over-counts, by an even number, when the cavity has levels below **L\* = K_IR/\|W2\|**, with K_IR = (n−2)F₀Cκ + 4(1+nλ)K₀m_E². This is a per-level model, conservative near threshold. On the grid: 632/676 points agree; the 44 that disagree all have C < 0. | D4, D5, E1–E6 |
| The corrected conjecture (NOTE.md §6) | **Necessary but not sufficient on saddles.** The per-level form of the same split must also hold at zero momentum: **K_IR ≤ 0**. With W1, W2 and λ > −1 this gave agreement at every saddle sampled (548/548 grid points and all scans). In the per-level model it suffices for every cavity: the condition is linear in the level, so the two ends cover every level. | §2.5, §4 |
| Region II (λ > −1/n) | The count is finite everywhere. It agrees with thermodynamics for a light scalar. A heavy scalar, **m_E² > (n−2)F₀C\|κ\|/(4(1+nλ)K₀)**, adds about one pair per cavity level below L\*. The scan is NOTE (c), m_E² = 0 … 130. | D4, E1, E3 |
| Natural metrics | The isotropic point and the Einstein block-diagonal metrics (C = c_E > 0) are IR-safe in AdS for every m_E² ≥ 0. **Jordan block-diagonal metrics are not**: C = c − n\|1+nλ\|a_S² can be negative. They then over-count once a cavity level lies below L\* (in AdS L₁ → 9/4 as the wall recedes), although NOTE.md §2.6 puts them in the window "for every ξ and φ₀". | E1, E6 |
| Flat cavities | κ = 0 removes the curvature term of K_IR. The C < 0 metrics that fail in AdS then agree. Region II fails once the scalar is massive enough for the cavity. | E4 |

---

## 1. Setup

- **Action.** S_E = ∫√g[−½F(φ)R + ½Z(∂φ)² + U(φ)] − ∮√γ F K, as in NOTE.md §2.1, with J = −F′(φ₀)/2 (= ξφ₀ for
  F = M² − ξφ²). Normalisation F₀ = 2, Z = 1, as in NOTE.md. The eigenvalues are therefore half those of LMS, whose
  normalisation is 1/16πG = 2.
- **Saddle.** Euclidean Schwarzschild–AdS₄ with ℓ = 1, f = 1 + r² − (r₊/r)(1 + r₊²), and a constant φ₀ with U′(φ₀) = −J R̄.
  - By A2 this is the condition V_E′(φ₀) = 0 for V_E = U F^(−n/(n−2)).
  - The Einstein-frame mass is K₀m_E² = μ₂ − 4J²R̄/((n−2)F₀), where μ₂ = U″ − F″R̄/2 is the Jordan-frame coefficient
    and K₀ = Z + 4(n−1)J²/((n−2)F₀).
  - m_E² is used as the scalar's parameter throughout.
- **Ensemble (LMS §3).**
  - The canonical ensemble in a spherical cavity at r₀ = 3√(3/11). This is LMS's y₊ = √(3/11), y₀ = 3.
  - Dirichlet data on the wall: induced metric and scalar, h_ij = 0 and p = 0.
  - Regularity at the horizon: a = b.
- **Sector.** LMS's static spherical sector, h = a f dτ² + b dr²/f + c r²dΩ², with h_rτ = 0, together with p(r).
- **Metric.** G(h, p) = G_λ(h, h) + 2β p tr h + c p², with G_λ(h, h) = tr h² + λ(tr h)² (LMS α = 2λ).
- **Rule.**
  - Physical modes are the eigenvalues of (Hess + wK, N) that do not move with w.
  - Gauge fixing: K = ∫|P†v|², with P†v = −2(div h + λ∇tr h + β∇p).
  - LMS's wall condition P†v = 0 now contains β p′. The gauge parameters vanish on the wall.
  - The count is #(Re μ < 0), with complex eigenvalues counted individually.
- **Thermodynamics.**
  - One negative mode if the specific heat at the wall is negative, i.e. dT_wall/dr₊ < 0 with T_wall = f′(r₊)/(4π√f(r₀)).
    For this cavity that is r₊ < √(3/11) exactly (B1).
  - Plus the negative modes of the Einstein-frame scalar operator K₀(−□ + m_E²) with Dirichlet data. There are none
    for m_E² ≥ 0.

## 2. Exact structure for constant-scalar saddles

### 2.1 Frame reduction (A3; numerically B3, B4)

The linear map A(h, p) = (h + a_S p g, p), with a_S = −4J/((n−2)F₀), has three properties:
- it fixes the gauge directions (L_ξ g, 0);
- it maps Dirichlet data to Dirichlet data;
- it turns the Jordan-frame Hessian into pure gravity (with F₀) plus K₀(−□ + m_E²) on p.

The pencil (Hess, N) is therefore congruent to (Hess_E, N_E), with

  N_E = G_λ(h_E, h_E) + 2β_E p tr h_E + C p²,  β_E = β − a_S(1+nλ) = (1+nλ)δ,  C = c − 2nβa_S + n(1+nλ)a_S².

- C is the norm of the Einstein-frame scalar direction (h, p) = (−a_S g, 1).
- On a constant-scalar saddle, the coupling J, the metric (λ, β, c) and Z enter the rule only through (λ, β_E, C, K₀)
  and m_E². This is NOTE.md's invariant form (δ, c_E), now for the full operator.
- The Jordan and Einstein computations agree to 10⁻¹¹ (B3).
- For β_E = 0 the spectrum is exactly the pure-gravity LMS spectrum together with K₀(L_j + m_E²)/C (B4).

### 2.2 The gauge sector (A4)

- The gauge operator P†P on ξ = Ξ(r)dr contains no matter parameter. LMS's spherical gauge-mode ODE (their §3.2)
  carries over unchanged.
- The linearised Bianchi identity ∇^a δE_ab = 0 holds with matter. So every physical mode with μ ≠ 0 satisfies the
  G-orthogonality condition in the bulk by itself.

### 2.3 The thermodynamic zero mode (C1)

Zero modes do not depend on G. At r₊ = √(3/11) the zero mode is the pure-gravity one:
- its scalar component vanishes in both frames, because the Einstein-frame scalar operator is invertible;
- its slice representative and its norm are therefore those of pure gravity, and the norm is positive.

Results:
- Every metric checked crosses zero at r₊ = √(3/11) with a positive-norm mode: |μ| ≤ 4·10⁻¹¹ and |p|/|h| ≤ 10⁻¹⁰.
  The eight metrics include the §2.8 counterexamples (a) and (b).
- The rule reads the thermodynamic transition in the right direction for every metric. Compare the de Sitter R₂
  transition of the Λ > 0 note, where the zero mode had negative norm and the transition was read backwards.
- Away from the transition the thermodynamic eigenvalue is −3.0289 at r₊ = 0.3 for all six in-window named metrics.
  At r₊ = 0.9 it lies between 2.047 and 2.082 (C2).

### 2.4 Index and pairs (D3)

- **(i) The Hessian's inertia is metric-independent.** Write the space as slice ⊕ gauge. The form Hess + wK is block
  diagonal there: the action vanishes on gauge directions, P† vanishes on the slice, and K ≥ 0 on gauge directions.
  So n₋(Hess + wK) = n₋(Hess|slice). This is a gauge-invariant count with no metric in it. Numerically it is
  N + (thermodynamic count) at all 2400 grid points: one conformal-factor direction per collocation interval, plus
  the thermodynamic mode.
- **(ii) The index.** By Haynsworth, Δ_I = n₋(Hess|slice) − n₋(N) = thermo + N − n₋(N). This equals the
  thermodynamic count exactly when the metric has one negative direction per point (n₋(N) = N). That covers W1 with
  λ > −1, and also λ = −1.2 with W1 < 0. It is computed from matrix inertia, without identifying eigenvectors.
- **(iii) The bookkeeping inside the window.** There n_W = 0 and the modes resolve cleanly, so

  count − thermo = 2·#(negative-norm unstable real modes) + #(unstable complex eigenvalues) ≥ 0, and it is even.

  This holds at 676/676 in-window points.
- **Consequence.** Inside the window the rule never misses the thermodynamic mode. It can only add spurious pairs.

### 2.5 The trace–scalar system and the per-level criterion (A5, A6, B6)

**The trace lemma with matter.** In the Einstein frame,

  g^ab δE_ab = (F₀(n−2)/4)[κt + (1+λ)□t + β_E □p − div D],  δE_φ = K₀(−□ + m_E²)p,

with D = div h + λ∇t + β_E∇p and κ = 2Λ/(n−2) = −3 here. On physical modes D = 0 and δE = μNv. The trace t and the
scalar p then obey a closed 2 × 2 system. B6 checks it pointwise on computed modes, complex pairs included, to 5·10⁻⁶.

**The per-level pencil.** On a common level −□ = L the system becomes the pencil (A(L), R), with g = (n−2)F₀/4 and

  A(L) = [[g(κ − (1+λ)L), −gβ_E L], [0, K₀(L + m_E²)]],  R = [[1+nλ, nβ_E], [β_E, C]].

The following hold exactly (A6):
- det R = (1+nλ)c − nβ². This is NOTE.md's W1, so det R < 0 in the window.
- det A(L) = −g K₀[(1+λ)L − κ](L + m_E²). This is < 0 for AdS and m_E² ≥ 0.
- So both eigenvalues have the sign of tr(R⁻¹A), and

  4 tr(adj R · A(L)) = L·W2 + K_IR,  K_IR = (n−2)F₀Cκ + 4(1+nλ)K₀m_E²,

  where W2 is NOTE.md's W2 in Jordan variables, exactly.

**Lemma (two ends).** Inside the per-wave window, with κ ≤ 0 and m_E² ≥ 0, level L > 0 is stable iff
L·W2 + K_IR < 0.
- The L → ∞ end is the per-wave W2.
- The L = 0 end is K_IR ≤ 0.
- The condition is linear in L. So it holds at every level iff it holds at both ends.
- Otherwise the levels below **L\* = K_IR/|W2|** are unstable, each giving a pair. This is a complex pair with
  Re < 0, or two real negative modes of opposite norm.

**What the IR end says.** Take m_E = 0. Then A(0) = diag(gκ, 0):
- the trace carries the negative action of the cosmological term;
- the Einstein-frame scalar direction carries no action.

Stability needs the G-orthogonal complement of that scalar direction, within the (t, p) plane, to have negative norm.
That complement is x = (C, −β_E), and G(x, x) = C · det G_(t,p). W1 makes det G_(t,p) negative, so the condition is
**C > 0** (in AdS). This is NOTE.md's "the negative direction is gravitational", evaluated at zero momentum instead of
on the principal symbol.
A scalar mass helps in region I (1+nλ < 0) and hurts in region II.

**A tachyonic scalar (m_E² < 0).** Each level with L < −m_E² has det A(L) > 0 and gives exactly one real negative
eigenvalue. These are the scalar's genuine Dirichlet negative modes, which the thermodynamic count includes. The
spurious-pair condition L·W2 + K_IR < 0 then applies only to the levels above −m_E².

**Applied to a cavity.** The per-level model takes L_j to be the Dirichlet levels of −□ on static spherical scalars.
- **Prediction:** thermo + 2·#{L_j < L\*} for m_E² ≥ 0.
- **The model is not exact.** In the cavity t and p obey different boundary conditions, so the true modes are not
  single-level. In every comparison it is conservative: it never under-counts, and its thresholds lie slightly on
  the unstable side (§3.4–3.6).

## 3. Results on Schwarzschild–AdS₄ cavities

### 3.1 Validation

| check | result |
|---|---|
| A1 | The linearised equations equal the Euler–Lagrange derivatives of the directly expanded action, symbolic in ℓ, the mass, F₀, J, Z, U″, F″. U″ and F″ enter only through μ₂. |
| B1 | dT_wall/dr₊ = 0 exactly at r₊ = √(3/11) for r₀ = 3√(3/11). LMS's §3.1 formula gives y₊\*(3) = √(3/11) exactly. Flat cavity r₀ = 1: transition at r₊ = 2/3. |
| B2 | LMS reproduced (scalar decoupled). For α = −0.6, −1, −1.5, −1.9 the lowest physical mode has positive norm and changes sign between 0.99 r\* and 1.01 r\*. |
| B3–B5 | Frame equivalence, the decoupled limit and N-convergence, each to ~10⁻¹¹. |

### 3.2 Outside the per-wave window (D1, D1b)

**λ > −1, strictly outside** (W1 or W2 violated). At every grid point (1420/1420) the count exceeds thermodynamics by
more than 2 and grows from N = 36 to N = 48.
- This includes the §2.8 counterexamples (a) λ = −½, β = 2, c = 1, J = 0 and (b) λ = 0, β = 0, c = −1, J = ½.
- Their counts at r₊ = 0.3 for N = 24, 36, 48, 60 are 27, 43, 57, 77 for (a) and 31, 47, 67, 87 for (b); the
  thermodynamic count is 1.
- NOTE.md's prediction (§6, "should disagree with thermodynamics on every saddle") is confirmed on this family.

**The one boundary metric with W1 < 0.** λ = 0, β = −1, c = 2, J = 0 has W2 = 0, so the per-wave verdict is marginal.
- It has K_IR = −24 < 0, so in the per-level model every level L > 0 is stable.
- The rule agrees with thermodynamics there.
- The three other W2 = 0 metrics have W1 > 0, so they lie outside the window and are counted under D1.

**λ = −1.2 (α = −2.4).**
- The matter-free gauge block has n_W ≈ N negative directions.
- The count disagrees with thermodynamics at all 300 points. It grows with N at 296 of them.
- The exception is β = 1/3, c = −1/4, J = −2, with counts 3, 3, 2, 1 against 1, 1, 0, 0. That metric has W1 > 0, so
  two negative directions per point, and a stable physical per-wave pencil.

### 3.3 Inside the per-wave window (D2, D4, D5)

The grid is NOTE.md's M1.8 grid: λ ∈ {−1.2, −0.9, −0.75, −0.5, −0.3, −0.2, 0, ½} × β ∈ {0, ⅓, −1, 2, 7/2} ×
c ∈ {−3, −¼, ½, 2, 9} × J ∈ {0, ½, −2}, at r₊ ∈ {0.3, 0.45, 0.6, 0.9}, with m_E = 0.

- **Finite.** The count is finite at all 676 in-window points: identical for N = 36 and 48.
- **Agreement.** 632/676 points agree with thermodynamics: region I 496/540, region II 136/136.
- **The 44 disagreements** are 11 region-I metrics, each at all four radii, all at J = −2. All have C < 0. All
  over-count by 2 to 16.
  - Example: λ = −0.75, β = ⅓, c = 9, J = −2 has L\* = 612 and gives 17, 17, 14, 10 against 1, 1, 0, 0.
- **The per-level criterion:**
  - every in-window point with K_IR ≤ 0 agrees (548/548);
  - the agree/disagree verdict is right at 676/676 sampled points;
  - the exact count is right at 669/676; at the other 7 (all J = −2) the model over-counts by 2 or 4.

### 3.4 Horizon-radius scans (E1)

Here r₀ = 3√(3/11), T is the thermodynamic count and L₁ the lowest Dirichlet level. All eleven metrics are inside
the per-wave window.

| r₊ | 0.15 | 0.3 | 0.5 | 0.53 | 0.6 | 0.8 | 0.9 | 1.1 | 1.2 | 1.3 | 1.5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| L₁ | 8.1 | 7.7 | 7.9 | 8.0 | 8.3 | 10.0 | 11.4 | 16.1 | 20.6 | 28.4 | 115 |
| pure gravity + decoupled scalar (K_IR = −12) | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| isotropic point, J = ½ (K_IR = −42) | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Einstein block-diag., J = 1, c_E = 1 (−12) | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| region II, NOTE (c), m_E = 0 (−36) | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| region II, M1.10d λ = ½ (−444) | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Jordan block-diag., J = ½, c = 1 (C = 0) | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Jordan block-diag., J = 1, c = 1 (C = −3, L\* = 6) | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Jordan block-diag., J = 1, c = 0.1 (C = −3.9, L\* = 11.1) | **3** | **3** | **3** | **2** | **2** | **2** | 0 | 0 | 0 | 0 | 0 |
| Jordan block-diag., J = 3/2, c = 0.1 (C = −8.9, L\* = 25.4) | **5** | **5** | **5** | **2** | **2** | **2** | **2** | **2** | **2** | 0 | 0 |
| region II, NOTE (c), m_E² = 30 (L\* = 21) | **3** | **3** | **3** | **2** | **2** | **2** | **2** | **2** | 0 | 0 | 0 |
| region II, NOTE (c), m_E² = 100 (L\* = 91) | **9** | **9** | **7** | **6** | **6** | **6** | **4** | **4** | **2** | **2** | 0 |

The full 21-radius table is in the log.
- The per-level prediction is exact at 229/231 (metric, r₊) pairs and never below the rule's count.
- The verdict is wrong at a single pair: NOTE (c), m_E² = 30, at r₊ = 1.2. That point lies in the band between the
  true threshold and the per-level one (§3.5).
- The extra modes disappear at radii unrelated to the thermodynamic transition.

### 3.5 Transitions without a zero mode (E2)

The extra pairs leave through a complex pair whose real part crosses zero. No zero mode is involved: the smallest |μ|
at the crossing is ≈ 2 and ≈ 4.4 in the two cases. This lies outside LMS's marginal-stability argument, as for the de
Sitter caps of the Λ > 0 note.

| metric | rule: crossing r₊ | rule: \|Im μ\| | per-level: L₁(r₊) = L\* | per-level: Im |
|---|---|---|---|---|
| Jordan block-diagonal, J = 1, c = 0.1 | 0.8773 | 64.9 | r₊ = 0.886 | ±61.8 |
| NOTE (c), m_E² = 30 | 1.1517 | 29.9 | r₊ = 1.200 | ±35.0 |

### 3.6 Scalar mass in region II (E3)

The metric is NOTE (c): λ = 0, β = 1, c = 3, J = 0, so C = 3 and K₀ = 1. Its K_IR = 4m_E² − 36 and L\* = m_E² − 9.
- The rule agrees with thermodynamics up to just above m_E² = 9 + L₁: the first jump is at 20 against 16.7 at
  r₊ = 0.3.
- After that it gains one pair (count + 2) near each m_E² = 9 + L_j. Every observed jump lies 1.6–4.3 above its
  per-level threshold.

| r₊ | jumps observed (grid 2.5) | per-level thresholds 9 + L_j |
|---|---|---|
| 0.3 | 20, 35, 60, 95 | 16.7, 31.3, 56.7, 93.4 |
| 0.9 | 22.5, 57.5, 120 | 20.4, 54.4, 115.7 |

### 3.7 A flat cavity (E4)

Λ = 0, r₀ = 1, transition at r₊ = 2/3; rule against thermodynamics at r₊ = 0.3, 0.5, 0.8:

| metric | rule | thermodynamics |
|---|---|---|
| Jordan block-diagonal, J = 3/2, c = 0.1 (C < 0; fails in AdS) | 1, 1, 0 | 1, 1, 0 (κ = 0, so K_IR = 0) |
| NOTE (c), m_E² = 0 | 1, 1, 0 | 1, 1, 0 |
| NOTE (c), m_E² = 60 | 7, 7, 4 | 1, 1, 0 |

In flat space L₁ → 0 as the wall recedes. The IR condition is then exactly K_IR ≤ 0.

### 3.8 A genuine matter instability (E5)

With m_E² = −(L₁ + 2) the scalar has one Dirichlet negative mode: a hair instability of the saddle.
- The rule counts it in every case. The tachyonic level has det(R⁻¹A) < 0, which gives one real negative eigenvalue.
- The Einstein block-diagonal, isotropic and NOTE (c) metrics give exactly thermodynamics + 1. For the first two,
  K_IR > 0 at this mass (143 and 26 at r₊ = 0.3), but L\* lies below −m_E², so no level above −m_E² is unstable.
- The C < 0 Jordan block-diagonal metric (J = 1, c = 1) gains one IR pair more at r₊ = 0.3, as the per-level model
  predicts: a negative m_E² raises K_IR in region I.

### 3.9 Larger cavities (E6)

In AdS the lowest level falls slowly as the wall recedes. At r₊ = 0.3, L₁ = 7.66, 5.00, 3.80, 3.23, 2.92 for
r₀ = 1.57, 3, 6, 12, 24. It decreases towards the Euclidean-AdS spectral bottom (n−1)²/4 = 9/4 and stays above it in
every case computed. These levels are a scalar Dirichlet problem, converged at N = 64 even for r₀ = 24.
- **The same metric can agree on one saddle and fail on another.** Jordan block-diagonal, J = 1, c = 1 has L\* = 6.
  It agrees with thermodynamics in the r₀ = 1.57 cavity. It over-counts by a pair at r₊ = 0.3 for r₀ = 3 and r₀ = 6.
  These are converged runs: N = 48 and 64 agree.
- The metrics with K_IR < 0 agree throughout.
- So in AdS, metrics with L\* < 9/4 should never fail, and metrics with L\* > 9/4 should fail in large enough
  cavities. This is the per-level model's statement. It was not tested beyond r₀ = 6: r₀ = 12 needs more than N = 64.

## 4. Verdict on the corrected conjecture

On constant-scalar Schwarzschild–AdS₄ saddles, l = 0 sector:

- **The UV half is confirmed.**
  - Outside the per-wave window [λ > −1, W1, W2] the rule disagrees with thermodynamics on every saddle tested. This
    includes NOTE.md's §2.8 counterexamples (a) and (b).
  - For λ > −1 the count is unbounded.
  - For λ < −1 the gauge block is negative, and the count is wrong at every point tested.
- **The thermodynamic mode is never lost.**
  - Whatever the metric, the zero mode at the transition is the pure-gravity one, with positive norm.
  - Δ_I is the thermodynamic count whenever the metric has one negative direction per point.
  - Inside the window the rule can only add pairs.
- **The corrected conjecture is necessary but not sufficient.** The statement in NOTE.md §6 is "one negative
  direction, positive gauge block, the negative direction is gravitational", with the last clause meaning W2. On
  actual saddles the alignment must also hold at the infrared end of the same trace–scalar pencil:

  > **K_IR = (n−2)F₀ C κ + 4(1+nλ) K₀ m_E² ≤ 0,**

  with κ = 2Λ/(n−2), C the norm of the Einstein-frame scalar direction, and m_E the Einstein-frame scalar mass.
  - W1, W2, λ > −1 and K_IR ≤ 0 together guarantee per-level stability at every level, in any cavity. This is for
    m_E² ≥ 0; for m_E² < 0 the condition applies to the levels above −m_E² (§2.5).
  - With K_IR > 0 the rule over-counts on the saddles whose lowest level lies below K_IR/|W2|. That threshold comes
    from the per-level model, which errs on the unstable side by 1–4% in r₊. In AdS cavities with a massless scalar
    this requires C < 0.
  - This is again "the negative direction is gravitational", now at zero momentum. With m_E = 0 in AdS it reads
    **C > 0**: the Einstein-frame scalar direction must have positive norm.
- **Region II** (λ > −1/n, which the symbol analysis opened) survives for light scalars:
  m_E² ≤ (n−2)F₀C|κ|/(4(1+nλ)K₀). It fails in large enough cavities for any m_E² > 0 when κ = 0, i.e. in flat cavities.
- **"Agreement with thermodynamics" belongs to the metric only once the infrared condition holds.** For K_IR > 0 it
  depends on the saddle (E6).

## 5. What this changes in `../matter_window_2026-10-15/NOTE.md`

Nothing there was edited. The relevant statements are:
- **§2.6 "Jordan block-diagonal (β = 0): the window is (−1, −1/n) × {c > 0}, for every ξ and φ₀".**
  - This is right per wave.
  - On AdS saddles it needs C = c − n|1+nλ|a_S² ≥ 0, which suffices for every cavity. Here a_S = −4J/((n−2)F₀).
  - Otherwise there are extra pairs once a cavity level lies below L\*.
    - In the r₀ = 1.57 cavity they appear for J = 1, c = 0.1, and for J = −2 at λ = −0.9 to −0.3 with c up to 9.
    - In the r₀ = 3 and 6 cavities they appear already for J = 1, c = 1 (E6).
  - The Einstein block-diagonal metrics and the isotropic point are IR-safe.
- **§2.5 "with matter, the rule can be made to converge at every λ > −1".** This is right per wave and on saddles,
  provided the scalar is light enough.
- **§6 "Prediction."** Confirmed for (a) and (b). For (c), "converges" is right, and agreement with thermodynamics
  holds for m_E² ≤ 9 + L₁ (E3).
- **§7 "principal symbol only".** This note supplies the infrared statement for constant-scalar saddles. The open
  items are hairy saddles, l ≥ 1, and charged saddles.

## 6. Limits

- **Sector.** l = 0, static, as in LMS. The l ≥ 1 sectors are not computed. LMS (§3.3) argue that angular momentum
  only raises the gravitational eigenvalues, and leave the lowest vector and tensor harmonics unchecked. With matter
  mixing this was not checked either.
- **Saddles.** Constant scalar only, so the Einstein-frame action is block diagonal and the coupling lives in the
  metric alone.
  - On a hairy saddle the action couples h and p at low momentum (∂φ̄ terms).
  - The gauge directions acquire ξ·∇φ̄, so β and c enter the gauge block.
- **Dimension.** Mostly n = 4, with one cavity size (r₀ = 3√(3/11)), plus larger cavities up to r₀ = 6 and one flat
  cavity.
- **The per-level model is a model.** Its ingredients are exact: the closed (t, p) system (A5, B6) and the
  two-ends lemma (A6). Assigning levels by the scalar's Dirichlet spectrum is empirical. It is conservative in every
  comparison made here.
- **The thermodynamic benchmark.** The specific heat at the wall, plus the scalar's Dirichlet operator. The scalar's
  boundary value is held fixed.
- **Unconverged runs.** Large cavities need N > 64 beyond r₀ ≈ 10. The r₀ = 12 runs were not converged and are not
  used.

## 7. Next steps

1. **A genuinely hairy AdS black hole.** Use a scalar with a profile, e.g. a designer-gravity or boson-star family.
   The action then couples h and p in the IR and the gauge block becomes matter-dependent. Test whether K_IR has a
   local analogue.
2. **RN–AdS in the grand canonical ensemble.** The NOTE.md §8 step 2: the Maxwell sector with the electric-slice
   question and the FFh mixing, which is first order in k.
3. **The l = 1 sector with matter mixing.** It contains the dipole, and for Λ > 0 the conformal Killing vectors.
4. **Optional, for the paper (not done here).** Remark 6.5 or the matter remark could say that the infrared end of
   the per-level split, K_IR ≤ 0, is the saddle-level complement of the per-wave window.
