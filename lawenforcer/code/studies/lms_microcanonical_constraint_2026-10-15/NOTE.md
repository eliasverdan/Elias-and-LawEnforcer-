# The microcanonical constraint mode: physical at the tip, a free-period mode at the wall

*15 October 2026. Follow-up to `../lms_microcanonical_caps_2026-10-15/NOTE.md` (§§1.1, 1.4, 3.3). Exploratory and not
refereed. Nothing outside this folder was changed, and nothing was committed.*

> **Update, later on 15 Oct.** A follow-up, `../lms_microcanonical_representative_2026-10-15/` (18/18 checks), revises
> the verdict, §5 and next step 1.
> - **The tip mode's index is the DeWitt signature of the area covector**, (1+2λ)/((n−2)(1+nλ)): timelike for α > −1,
>   null at −1. It is there only when T is integrated before LMS's rotation, with MS's conical T (T-first, as in both
>   constructions here). MS's regulator with its runaway kept (§1.3) gives the Laplace-last index.
> - **Laplace-last**, the inverse Laplace transform of LMS's canonical Z(β), needs no representative. In it black holes
>   have index 0 at every α in the window, and caps −1 (thermodynamics: 0). So "unstable for every α > −1, in every
>   construction" holds for T-first only, and in Laplace-last α = −1 is not special.
> - **The representative is canA**, equal to Laplace-last for α < −1. mic is not a representative but the unreduced
>   cone + period space, with the period counted twice. Carlip–Teitelboim's phase space selects neither norm.
>
> The tip mode's eigenvalue, closed form, smearing and anatomy (§2) stand.

## Files

| file | contents |
|---|---|
| `lms_microcanonical_constraint.py` | one script, sections X (exact action with the conical direction kept), T (the T-explicit construction), W (the wall-type mode), S (smeared constraint), A (anatomy of the tip mode), G (the comparison grid); `python lms_microcanonical_constraint.py [X T W S A G]`. It imports `../lms_microcanonical_caps_2026-10-15/lms_microcanonical_caps.py` and, through it, the 15 Oct engine, both unchanged |
| `lms_microcanonical_constraint_log.txt` | full run: **all checks pass, 27/27, in 24 min** |
| `grid.json` | the G table: counts, indices and negative modes for every (α, geometry, ensemble) |

Methods are tagged in the log: `[symbolic]` (sympy), `[numerical]` (mpmath at 40 digits for the action checks;
Chebyshev collocation for the spectra, as on 15 Oct).

## Verdict

**Physical: the constraint mode is not an artefact of the sharp point condition. But only half of the 15 Oct
"constraint mode" is a constraint mode, so only half of the α = −1 specificity survives.** The 15 Oct mode is two different
modes, one on each side of α = −1.

- **The tip mode is physical.** It lives on black holes for α > −1 and on caps for α < −1, and it is created by fixing the
  horizon area.
  - It survives the construction of the brief unchanged: −20.21 in both for flat cavities at α = −0.9, −38.30 for caps
    at α = −1.1.
  - It survives smearing: with the area averaged over a disk, a Gaussian or an annulus of size ε, its eigenvalue
    converges to the point value as ε → 0.
  - It survives Marolf–Santos's own regulator of the T-integral.
  - It has a closed form, μ(1+2λ) → −(n−2) f′(r_t)/r_t, which is −∇²A/A at the bolt.
  - It is the conformal mode of the Euclidean (τ, r) cigar at the bolt. Fixing the area frees it, and its DeWitt norm is
    ∝ (1 + 2λ).
- **The wall mode is not a constraint mode.** It lives on black holes for α < −1 and on caps for α > −1.
  - It is already an eigenvalue of the free-period space V, with no area constraint at all (to 10⁻¹¹ near α = −1).
  - It does not move when the constraint is smeared or regulated (spread ≤ 5·10⁻⁸).
  - It is absent as soon as the period is carried by the T-direction alone.
  - It is the same conformal mode, at the wall, freed by the free smooth period.
  - For a few geometries on that side, the 15 Oct index is carried instead by the marginal spike. That is T counted a
    second time, and it is not a constraint mode either.

**What survives of the α = −1 specificity.** In the construction of the brief, β at fixed smooth metric is kept as T and
integrated first on its imaginary contour. There, black holes in cavities:
- are LMS-stable for every sampled α ≤ −1 (−1.38 … −1; d = 4 and 5; flat and AdS; y₀ = 1.2 … 6);
- have exactly one negative mode, the tip mode, for every α > −1.

Marolf–Santos's result is therefore **not** special to α = −1: α = −1 is the upper edge of a stability window. What
survives of the 15 Oct statement holds in every construction:
- black holes are microcanonically LMS-unstable for α > −1, and caps for α < −1 (the tip mode);
- α = −1 is the only value at which neither has a tip mode, i.e. the only value at which black holes and caps both have
  Δ_I = 0.

**A side effect on the 15 Oct cap result.** In the construction of the brief, small caps (R ≤ 0.3 in d = 4) keep the
canonical index-neutral pair for α ≥ −1, at α = −1 too (LMS count 2, Δ_I = 0). The 15 Oct "no LMS-negative mode for any
cap at α = −1" needs the free smooth period. The index statement does not.

## 0. Corrections to the brief

1. **The point constraint creates one extra mode, not one of two kinds.** Only the tip mode is a constraint mode. The wall
   mode of the 15 Oct table (§1.4 there) is an eigenvalue of V before any constraint is imposed. Fixing the area leaves
   it in place; for black holes it only removes V's Brown–York (Allen) mode next to it (W1).
2. **Marolf–Santos do both things.**
   - Their formal construction is the brief's: Ψ_β changes β at fixed rest of the metric, which is conical, and they
     integrate T first.
   - Their stability computation then evaluates everything on the smooth representative Ψ̃ (period free, a(r₀) free,
     c(r₊) = 0, smooth tip). That is the 15 Oct setup, called "mic" here.
   - The construction of the brief keeps the period in T alone. It is called "canA" here.
3. **No construction removes the point condition.** The β-direction couples to the rest of the metric only through the
   horizon area (X2, exact). So the T-integral on its imaginary contour is exactly δ(c(r_t)). The sharpness belongs to
   the microcanonical ensemble (H fixed), not to the 15 Oct implementation. What a construction can change is where the
   period sits, and with it the DeWitt norm of the remaining modes.

## 1. Keeping the β-direction (X, T)

### 1.1 Spaces

Setup and conventions are those of 15 Oct: the static spherical sector h = a f dτ² + b dr²/f + c r² dΩ², units 32πG = 1,
LMS's gauge term, physical modes = the eigenvalues that do not move with the gauge parameter. r_t is the Euclidean tip
(the bolt), R the wall. Every space below has c(R) = 0 and P†h = 0 at the wall.

| space | tip | wall period | ensembles |
|---|---|---|---|
| U | conical allowed, a(r_t) ≠ b(r_t) | free | — |
| V | smooth, a(r_t) = b(r_t) | free | `V` (= Brown–York); `mic` = V + area fixed (15 Oct, Marolf–Santos's Ψ̃) |
| V₀ | smooth | fixed | `can`; `canA` = V₀ + area fixed (the brief's construction) |

### 1.2 Exact structure (X1–X2)

Let κ_c = (2, 0, 0): a uniform rescaling of g_ττ. This is "β at fixed smooth metric", Marolf–Santos's Ψ_β, and it is
conical. The exact action is computed including the δ-function curvature at the tip.
- **X1.** Along κ_c, J′ = J″ = 0: J = β(H − E) − A/4G is constant on this line.
- **X2a.** J′ = 0 for every conical perturbation. The background is stationary in the conical directions too: smoothness
  is the equation of motion of the cone angle, which is conjugate to the area (Carlip–Teitelboim).
- **X2b.** For u = t κ_c + v with v smooth,

  > J″(u) = 2 t ℓ_A(v) + Q_V(v, v),  ℓ_A(v) = |f′(r_t)| (n−2) r_t^{n−2} c(r_t) = δA/(4Gβ).

  X1, X2a and X2b are verified to 40 digits on three backgrounds (d = 4 Schwarzschild, d = 4 and 5 de Sitter caps).

So with β = β₀ + iT the action is linear in T, and the T-integral on the imaginary contour is exactly δ(ℓ_A) = δ(c(r_t)).
What is left is the Gaussian over the area-fixed metrics. Two ways of finishing differ only in which representative of
g̃ carries the DeWitt norm:
- **canA, the brief's construction.** g̃ is smooth at the reference period, and the period varies only through T.
  Nothing is counted twice. There is no marginal spike, and no eigenvalue is set aside, at α = −1 either (T2).
- **mic, Marolf–Santos's Ψ̃ and the 15 Oct setup.** g̃ is represented by its smooth metric with its own period. T then
  comes back through V. Smoothness at the tip is a point condition the quadratic form does not see, so cones are limits
  of smooth metrics (A2). The 15 Oct marginal spike is the shadow of T, a zero mode.

### 1.3 Two other ways to keep T (T3, T4)

- **Marolf–Santos's regulator.** f_E(T) = e^{−iET − σ²T²/2G} makes the T-integral Gaussian. It adds the penalty
  k ℓ_A ⊗ ℓ_A, with k = G/σ².
  - As k → ∞ every finite eigenvalue converges to canA (on V₀) or to mic (on V), tip mode included.
  - There is one extra runaway eigenvalue ∝ −kN². It grows with the grid at fixed k (ratio to (N/80)² = 1.000, 0.999,
    0.998, 0.997), so it sits at infinity in the continuum and is set aside, as on 15 Oct.
- **T in the LMS pencil with its own norm ν.** This interpolates between the canonical spectrum (ν → ∞) and canA
  (ν → 0).
  - At α = −0.9 the Gross–Perry–Yaffe mode (−0.76) turns continuously into the tip mode (−20.21).
  - At α = −1.1 it becomes a positive-norm runaway (−206, −9221, −4·10⁵ at ν = 10⁻³, 10⁻⁵, 10⁻⁸). This is LMS-negative at
    every finite ν.
  - So applying LMS's rule to T itself manufactures spurious modes. T's contour is prescribed, and T has to be
    integrated exactly.

## 2. The tip mode is physical (T1, S, X3, A)

### 2.1 Task 1: the T-explicit construction keeps it (T1)

| α | flat y₀ = 3 | flat y₀ = 6 | AdS y₀ = 4 | cap R = 0.3 | cap R = 0.5 | cap R = 0.9 |
|---|---|---|---|---|---|---|
| −0.6 | −4.727 / −4.739 | −4.715 / −4.715 | −21.76 / −21.76 | — | — | — |
| −0.9 | −20.21 / −20.21 | −20.21 / −20.21 | −82.18 / −82.18 | — | — | — |
| −1.1 | — | — | — | −38.30 / −38.30 | −38.30 / −38.30 | −38.19 / −38.23 |
| −1.3 | — | — | — | −11.76 / −11.55 | −11.31 / −11.54 | −11.12 / −11.43 |

Tip-mode eigenvalue, canA / mic; "—" means no tip mode in either. It is present exactly where f′(r_t)(1+2λ) > 0. Its
eigenvalue does not depend on how the period is treated: the two agree to better than 0.15|1+2λ|, and to 10⁻⁴ near
α = −1.

### 2.2 Task 2: smearing keeps it (S)

The area variation r^{n−2}c is averaged over a neighbourhood of the tip of coordinate size ε. In these coordinates the
cigar's 2D area element is dτ dr, so r − r_t < ε is a disk. Three weights:
- 'hat', a disk average;
- 'gauss', ∝ e^{−(r−r_t)/ε} ∝ e^{−ρ²/ρ_ε²};
- 'annulus', ε < r − r_t < 2ε, which does not touch the tip.

| geometry, α (point value μ₀) | weight | ε = 3·10⁻³ | 10⁻³ | 3·10⁻⁴ |
|---|---|---|---|---|
| flat y₀ = 3, α = −0.9 (−20.215) | hat / gauss / annulus | 2.9·10⁻³ / 6.0·10⁻³ / 1.1·10⁻² | 7.9·10⁻⁴ / 1.7·10⁻³ / 2.9·10⁻³ | 1.8·10⁻⁴ / 4.2·10⁻⁴ / 7.0·10⁻⁴ |
| AdS y₀ = 4, α = −0.9 (−82.173) | hat / gauss / annulus | 4.2·10⁻⁴ / 4.7·10⁻⁴ / 2.4·10⁻³ | 5.5·10⁻⁴ / 5.5·10⁻⁴ / 3.9·10⁻⁴ | 3.1·10⁻⁴ / 4.3·10⁻⁴ / 5.4·10⁻⁴ |
| cap R = 0.5, α = −1.1 (−38.297) | hat / gauss / annulus | 3.8·10⁻³ / 5.0·10⁻³ / absent | 2.0·10⁻³ / 3.0·10⁻³ / 3.8·10⁻³ | 8.8·10⁻⁴ / 1.4·10⁻³ / 1.9·10⁻³ |

The entries are |μ(ε)/μ(0) − 1| for the tip mode in canA; mic gives the same digits (S1).
- Counts and indices equal those of the point constraint for every ε ≤ 10⁻³ (S2).
- The smeared eigenvalues at N = 160 and 240 agree to 10⁻⁷ (S3).
- For AdS the mode is narrower, so the approach to the point value starts below ε ≈ 10⁻³. A scratch check, not in the
  log, gives 1.4·10⁻⁴ and 4.8·10⁻⁵ at ε = 10⁻⁴ and 3·10⁻⁵.

The smearing has to be finer than the mode itself, and the mode shrinks as α → −1 (S4):

| \|1+2λ\| | 0.2 | 0.1 | 0.05 | 0.03 | log-log slope |
|---|---|---|---|---|---|
| flat y₀ = 3 (α = −1 + \|1+2λ\|) | 0.0174 | 0.0108 | 0.00725 | 0.00555 | 0.60 |
| cap R = 0.5 (α = −1 − \|1+2λ\|) | — | 0.0074 | 0.0059 | 0.0049 | 0.34 |

These are the thresholds ε* for the top-hat weight, as a coordinate size r − r_t; the proper radius is 2√(ε*/\|f′\|).

So a **fixed** smearing removes the tip mode only inside a window around α = −1, and the window closes as ε → 0. The
point constraint is the limit, not an artefact.

### 2.3 What it is (X3, A1, A2)

- **X3 (symbolic, d = 4, 5).** On the 2D conformal direction of the cigar, (a, b, c) = (φ, φ, 0), the bulk Hessian
  density is exactly −2Ũ(r)φ², with no derivative terms, because 2D gravity is topological. Here
  Ũ = (n−2)(f r^{n−3})′ = ∇²(r^{n−2}) on shell. The DeWitt norm density is 2(1+2λ) r^{n−2} φ². At the bolt the
  Rayleigh quotient is −(n−2) f′(r_t)/(r_t(1+2λ)).
- **A1.** The tip mode tends to exactly this value:

| background | f′(r_t) | \|μ/μ_tip − 1\| at \|1+2λ\| = 0.1 | at 0.03 |
|---|---|---|---|
| flat, d = 4, r_t = 0.5, 1, 2 | 2, 1, 0.5 | 1.08·10⁻² | 4.45·10⁻³ |
| flat, d = 5, r_t = 1, 2 | 2, 1 | 1.81·10⁻² | 6.23·10⁻³ |
| AdS, d = 4, ℓ = 1 | 4 | 2.72·10⁻² | 8.55·10⁻³ |
| AdS, d = 4, ℓ = 3 | 1.33 | 1.66·10⁻² | 5.81·10⁻³ |
| de Sitter caps, d = 4, r_c = 1, 2 | −2, −1 | 4.26·10⁻² | 1.26·10⁻² |
| de Sitter cap, d = 5 | −2 | 4.51·10⁻² | 1.34·10⁻² |

  canA, N = 160. Black holes are taken at α = −1 + |1+2λ| and caps at α = −1 − |1+2λ|. The deviation shrinks roughly
  linearly in |1+2λ|, and it is the same for every r_t: the problem is scale covariant.

- **A2.** Its eigenvector is a cone at the bolt.
  - c ≈ 0, and a ≈ b ≈ C_log log(r − r_t). A logarithmic conformal factor is a conical excess of 2π·2(1+λ)C_log.
  - The jump (a − b)(0⁺) equals 2(1+2λ)C_log. The LMS slice condition imposes this jump on any logarithmic term.
  - So the engine's a(r_t) = b(r_t) holds only inside the first grid cell: smoothness at the tip is a point condition
    the quadratic form does not see.

| case | (a−b)(0⁺)/C_log against 2(1+2λ): deviation at N = 160 / 240 | \|c/a\| near the tip |
|---|---|---|
| flat y₀ = 3, α = −0.9 | 0.107 / 0.053 | 8·10⁻⁵ |
| flat y₀ = 3, α = −0.95 | 0.203 / 0.107 | 4·10⁻⁵ |
| AdS y₀ = 4, α = −0.9 | 0.168 / 0.087 | 5·10⁻⁵ |
| cap R = 0.5, α = −1.1 | 0.048 / 0.018 | 5·10⁻⁵ |
| cap R = 0.5, α = −1.05 | 0.093 / 0.044 | 3·10⁻⁵ |

- **A3.** The Lagrange multiplier of the area row, taken from the KKT system of the constrained pencil, equals the
  eigenvector's conical angle times the bordered coupling |f′(r_t)|(n−2)r_t^{n−2} of X2. The ratio tends to 1 as N grows:

| case | N = 160 | 240 | 320 | 420 |
|---|---|---|---|---|
| flat y₀ = 3, α = −0.9, canA | 1.2522 | 1.1416 | 1.0962 | 1.0685 |
| cap R = 0.5, α = −1.1, canA | 1.1306 | 1.0760 | 1.0534 | 1.0396 |
| flat y₀ = 3, α = −0.9, mic | 1.2522 | 1.1416 | 1.0962 | 1.0685 |

  The tip mode is the area constraint balanced by a conical excess at the bolt: the Carlip–Teitelboim pair (cone angle,
  area), inside the eigenproblem.

**Reading.** Fixing the bolt area frees the cigar's conformal mode at the bolt.
- Its action has the sign of −∇²A at the bolt: negative at a black-hole bolt (f′ > 0), positive at a cosmological one.
- Its DeWitt norm has the sign of 1 + 2λ.
- LMS's rule leaves it unrotated for α > −1 and rotates it for α < −1. It is therefore LMS-negative exactly when
  f′(r_t)(1+2λ) > 0.
- Nothing in the construction of the microcanonical ensemble removes it. It is as physical as LMS's rule.

## 3. The wall mode is a free-period mode (W)

- **W1.** Every 15 Oct wall-type mode is an eigenvalue of V, with no area constraint at all. The relative difference is
  ≤ 10⁻¹⁰ for |1+2λ| ≤ 0.1, and 10⁻³–8·10⁻³ at |1+2λ| = 0.3–0.4.
- **W2.** It does not see the constraint: −29.1982 (flat y₀ = 3, α = −1.1) and −3708.743 (cap R = 0.3, α = −0.9) are the
  same for ε = 0.1 … 0.001, for the regulator k = 10² … 10⁸, and in V. The relative spread is 6·10⁻¹⁰ and 5·10⁻⁸.
- **W3.** It is absent when the period is fixed (can, canA).
- **W4.** It is the cigar's conformal mode at the **wall**.
  - a(R)/b(R) = 0.9994 … 1.0000.
  - The free period a(R) frees it there, and the LMS slice condition confines it to a layer of width R|1+2λ|/(n−2).
    The measured decay length is 0.996–1.017 times that width.
  - Its action is the Brown–York wall term, so μ(1+2λ)² → −k_wall² = −(n−2)² f(R)/R², with k_wall the mean curvature of
    the wall sphere. Measured: 0.999, 1.008, 0.985, 0.978, 0.963 times that, at |1+2λ| = 0.01–0.03.
- **The marginal spike.** For some geometries on the same side, mic's index comes not from the wall mode but from the
  15 Oct marginal spike: caps with R ≥ 0.5 at α = −0.6, R = 0.9 at α = −0.9, and the smallest black-hole cavities below
  −1. The spike is T counted a second time (§1.2). A smeared constraint lifts it to a finite mode of the same sign, for
  example −0.0022 → −1.88 for the R = 0.9 cap at α = −0.9 (G3). That supports the 15 Oct convention of counting it by its
  sign. But it is no more a constraint mode than the wall mode is, and canA does not have it.

## 4. Task 3: the grid (G), d = 4

**T-explicit construction (canA).** LMS count/Δ_I; T marks the tip mode.

| geometry | α = −0.6 | α = −0.9 | α = −1 | α = −1.1 | α = −1.3 |
|---|---|---|---|---|---|
| flat y₀ = 1.2 | 1/+1 T | 1/+1 T | 0/+0 | 0/+0 | 0/+0 |
| flat y₀ = 2.0 | 1/+1 T | 1/+1 T | 0/+0 | 0/+0 | 0/+0 |
| flat y₀ = 3.0 | 1/+1 T | 1/+1 T | 0/+0 | 0/+0 | 0/+0 |
| flat y₀ = 6.0 | 1/+1 T | 1/+1 T | 0/+0 | 0/+0 | 0/+0 |
| AdS y₀ = 1.5 | 1/+1 T | 1/+1 T | 0/+0 | 0/+0 | 0/+0 |
| AdS y₀ = 2.0 | 1/+1 T | 1/+1 T | 0/+0 | 0/+0 | 0/+0 |
| AdS y₀ = 4.0 | 1/+1 T | 1/+1 T | 0/+0 | 0/+0 | 0/+0 |
| cap R = 0.05 | 2/+0 | 2/+0 | 2/+0 | 3/−1 T | 3/−1 T |
| cap R = 0.1 | 2/+0 | 2/+0 | 2/+0 | 3/−1 T | 3/−1 T |
| cap R = 0.3 | 2/+0 | 2/+0 | 2/+0 | 3/−1 T | 3/−1 T |
| cap R = 0.5 | 0/+0 | 0/+0 | 0/+0 | 1/−1 T | 1/−1 T |
| cap R = 0.7 | 0/+0 | 0/+0 | 0/+0 | 1/−1 T | 1/−1 T |
| cap R = 0.9 | 0/+0 | 0/+0 | 0/+0 | 1/−1 T | 1/−1 T |

**15 Oct construction (mic).** LMS count/Δ_I; T marks the tip mode.

| geometry | α = −0.6 | α = −0.9 | α = −1 | α = −1.1 | α = −1.3 |
|---|---|---|---|---|---|
| flat y₀ = 1.2 | 1/+1 T | 1/+1 T | 0/+0 | 3/−1 | 1/−1 |
| flat y₀ = 2.0 | 1/+1 T | 1/+1 T | 0/+0 | 1/−1 | 1/−1 |
| flat y₀ = 3.0 | 1/+1 T | 1/+1 T | 0/+0 | 1/−1 | 1/−1 |
| flat y₀ = 6.0 | 1/+1 T | 1/+1 T | 0/+0 | 1/−1 | 1/−1 |
| AdS y₀ = 1.5 | 1/+1 T | 1/+1 T | 0/+0 | 1/−1 | 1/−1 |
| AdS y₀ = 2.0 | 1/+1 T | 1/+1 T | 0/+0 | 1/−1 | 1/−1 |
| AdS y₀ = 4.0 | 1/+1 T | 1/+1 T | 0/+0 | 1/−1 | 1/−1 |
| cap R = 0.05 | 3/+1 | 1/+1 | 0/+0 | 1/−1 T | 1/−1 T |
| cap R = 0.1 | 3/+1 | 1/+1 | 0/+0 | 1/−1 T | 1/−1 T |
| cap R = 0.3 | 3/+1 | 1/+1 | 0/+0 | 1/−1 T | 1/−1 T |
| cap R = 0.5 | 3/+1 | 1/+1 | 0/+0 | 1/−1 T | 1/−1 T |
| cap R = 0.7 | 1/+1 | 1/+1 | 0/+0 | 1/−1 T | 1/−1 T |
| cap R = 0.9 | 1/+1 | 1/+1 | 0/+0 | 1/−1 T | 1/−1 T |

- **G1.** In the T-explicit construction (canA):
  - black holes are 1/+1 (the tip mode) for α > −1 and 0/0 for α ≤ −1;
  - caps have Δ_I = −1 with the tip mode for α < −1, and Δ_I = 0 without it for α ≥ −1. Small caps keep the canonical
    index-neutral pair.
- **G2.** The 15 Oct mic table is reproduced: Δ_I = sign(1+2λ) everywhere.
- **G3.** Smearing over r − r_t < 10⁻³ reproduces the point constraint in every entry.
  - The tip mode is present in the same entries.
  - canA has identical counts and indices.
  - mic has identical indices. Its counts differ only by index-neutral pairs, because the smeared constraint lifts the
    marginal spike to a finite mode of the same sign.
- **G4.** For |1+2λ| ≤ 0.1, every mic mode that canA lacks and that carries the sign of the index is an eigenvalue of V
  (within 2%; in fact to 10⁻⁹). At |1+2λ| = 0.3–0.4 the match is still 10⁻⁹–8·10⁻³, with two exceptions: the
  y₀ = 2 cavities at α = −1.3 (21% flat, 6% AdS). There V pairs its wall mode with its Allen mode, and the area
  constraint removes the partner.
- **G5.** Over the whole 15 Oct window, black holes in canA are stable exactly for α ≤ −1 (d = 4: flat y₀ = 1.2 … 6 and
  AdS y₀ = 1.5 … 4; d = 5: flat and AdS).

The thermodynamic expectation (the reduced microcanonical action) is 0 for every entry.

## 5. Reading

**Both 15 Oct modes are one object.** It is the conformal mode of the Euclidean (τ, r) cigar. 2D gravity is topological,
so this direction has no kinetic term: its action is a pure potential, and its DeWitt norm is 2(1+2λ)r^{n−2}φ², which
vanishes exactly at α = −1. That is why α = −1 is special. In the full problem the LMS slice ties the conformal mode to
the other components, and it is not an eigenmode on its own. It becomes one wherever a boundary condition frees it:
- **at the bolt**, when the area is fixed (all microcanonical constructions);
- **at the wall**, when the period is a smooth deformation (V, the Brown–York ensemble, and Marolf–Santos's smooth
  representative).

**Which parts are physical.**
- The tip mode belongs to the microcanonical ensemble itself. It appears whenever H, i.e. the bolt area at linear order,
  is fixed, whatever carries the period and however the constraint is regularised.
- The wall mode belongs to the choice of representative for the period. It exists without the area constraint, and it
  disappears when the period is carried by Marolf–Santos's conical β-direction alone.
- So does the marginal spike, which is T counted twice.

On the quotient by T the two finishes have the same action. They differ in the DeWitt norm, and mic also keeps T itself
as a zero mode. LMS's rule depends on the norm, so its microcanonical verdict for black holes below α = −1, and for caps
above it, is not fixed by the ensemble.

**What survives of the α = −1 specificity.**
- Robust, in every construction:
  - black holes are microcanonically unstable for every α > −1, and caps for every α < −1;
  - α = −1 is the unique value at which neither is.
- Construction-dependent:
  - whether black holes are stable for α < −1: yes in the T-explicit construction, no with the smooth representative;
  - whether small caps have LMS count 0 or 2 for α ≥ −1. The index is 0 in both.
- At α = −1 itself the bolt's conformal mode is DeWitt-null in every construction: an infinite eigenvalue, which the rule
  cannot judge. In canA nothing has to be set aside by hand: no finite eigenvalue corresponds to it.

The 15 Oct sentence "MS's microcanonical stability holds only at α = −1" should become:
- **"it fails for every α > −1, because of the bolt's conformal mode;**
- **for α < −1 it depends on how the period is represented;**
- **it holds there when the period is carried by Marolf–Santos's conical β-direction alone."**

## 6. Status

**New:**
- The exact bordered structure of the microcanonical action with the conical β-direction kept (X1–X2). T couples only
  through δA, so the point condition is intrinsic to fixing H.
- The 2D-conformal identity (X3), and the identification of both 15 Oct modes as the cigar's conformal mode, with closed
  forms: μ(1+2λ) → −∇²A/A at the bolt, and μ(1+2λ)² → −k_wall².
- The split of the 15 Oct constraint mode: the tip mode is physical (it survives the T-explicit construction, smearing
  and MS's regulator); the wall mode is a free-period mode of V.
- The T-explicit construction, in which black holes are stable for every sampled α ≤ −1.
- The smearing threshold ε*(α).

**Known:**
- Marolf–Santos's α = −1 result, reproduced again here (canA and mic at α = −1).
- The conjugacy of conical angle and area (Carlip–Teitelboim; Bañados–Teitelboim–Zanelli).
- 2D gravity is topological, so the conformal mode's action is a potential (standard in 2D dilaton gravity).

**Caveats:**
- Only the spherical, τ-independent sector was studied. The l = 1 results of 15 Oct are unchanged.
- The choice of representative for the DeWitt norm after T is integrated is a real ambiguity of LMS's rule in the
  microcanonical ensemble. Two natural choices are compared here. Marolf–Santos's paper uses one formally and the other
  computationally, and does not decide between them.
- Most results are d = 4; d = 5 enters through A1, G5 and spot checks.
- The window was sampled down to α = −1.38 only, the lower end of the 15 Oct scan.

**Possible next steps:**
1. Settle the representative question from first principles. One route is the phase-space path integral, in which β and
   the conical angle are conjugate to E and A, and the DeWitt norm is replaced by the canonical structure.
2. Schwarzschild–de Sitter cavities, which have two bolts: fixing H then fixes one combination of the two areas.
3. The τ-dependent m = ±1 sector.
