# Beyond the photon sphere: the AdS extension

*11–12 November 2026, after `PROOF.md`. §§1–2 refereed on 12 November with no error found; §§4–6 not refereed. Four dimensions, static spherical sector. Nothing outside this
folder was changed, and nothing was committed.*

> **Update, later on 12 Nov.** A further attempt succeeded: see `ADS2.md`. One identity that is regular through r\*
> excludes complex eigenvalues from the left half-plane at every wall radius, and a monotonicity argument handles
> the real axis in AdS. The verdict below records the earlier state; §§4–5 remain a correct description of what
> happens at r\*. `ADS2.md` is not yet refereed.

## Verdict

**Not proved.** For AdS cavities with the wall beyond r\* = 3m/2 the stability statement holds in every stable
case computed, but I do not have a proof. The attempt produced three things:

1. **A second, elementary proof of the theorem of `PROOF.md`** (walls inside r\*), from one energy identity. It
   needs no representation theorem. See §2.
2. **An exact formula for Im(μW) valid at every wall radius**, and with it a sharper criterion: an eigenvalue in
   the closed second quadrant needs Im(μW) ≤ 0. Numerically Im(μW) > 0 there in all 16 stable AdS cavities beyond
   r\* that were tried, and it fails in the unstable ones. See §3–4.
3. **The reason the first proof stops at r\*, in exact terms.** At R = r\* the function W is the constant R/f.
   Beyond it W leaves the Nevanlinna class: it acquires one sign-reversed pole, born at μ = 2/ℓ². The
   thermodynamic transition is that pole crossing μ = 0. See §5.

| piece | status |
|---|---|
| Energy identity (E1) and the monotone quantity J − k\|b\|²/3 | proved; regular forms only inside r\* |
| Second proof inside r\*: Im(μW) > 0 on the second quadrant | proved; 4,200 points checked, no failure |
| Formula for Im(μW) at any R | proved; agrees with direct evaluation to 10⁻¹⁵ |
| Integration through r\* (apparent singularity, no logarithm) | checked: two contours agree to 8·10⁻¹¹ |
| Im(μW) > 0 beyond r\* for stable AdS cavities | **numerical only**: 16 geometries × 210 points |
| Sufficient conditions (α), (β) of §4 | cover 50–100 % of those points, not all |

## 1. The energy identity

With the system and notation of `PROOF.md` §1, k = r³f/Δ, and any complex μ:

> (E1)  d/dr [k c b̄] = r² f (μr² − 2f) |b|²/Δ² − r² |c|².

*Proof.* Compute (kc)′ from the c-equation and k′/k = −tr M₀, multiply by b̄, and use the b-equation for b̄′. The
cross terms cancel. ∎

Integrated from the bolt, for R < r\*:

> k c b̄ |_R = μ I₁ − J,   I₁ = ∫ r⁴f |b|²/Δ²,   J = ∫ (2r²f² |b|²/Δ² + r² |c|²),

so m = c/b = μ a₁ − j with a₁ = I₁/(k|b|²) > 0 and j = J/(k|b|²) > 0. The imaginary part is the Green identity of
`PROOF.md`.

A second monotone quantity, for any μ:

> d/dr [J − k|b|²/3] = r² |c + b/3|² + (r²/(9Δ²)) [2Δ² + 18 f s r²] |b|² ≥ 0.

The bracket is the same combination as in the barrier at m = −1/3. Hence **j > 1/3 for R < r\*, for every complex
μ**. This is the integrated form of that barrier, and it is where Λ ≤ 0 enters.

## 2. The second proof inside r\*

With q = p/2 + 2f and W = R(1+3m)/(f + qm), direct algebra gives, for any R and any μ with Im μ ≠ 0,

> Im(μW) · |f + qm|² / (R Im μ) = P := f + 3q|m|² − (q+3f) j + 6f Re(μ) a₁,
>
> where a₁ = Im m / Im μ and j = Re(μ) a₁ − Re m.

For R < r\*: a₁ > 0, j > 1/3, q − 3f = Δ/2 > 0. Put w = j + |Re μ| a₁ for Re μ ≤ 0. Then |m|² ≥ w² and

> P ≥ f + 3q w² − (q+3f) w + (q−3f)|Re μ| a₁ ≥ (3w − 1)(q w − f) > 0,

because w > 1/3 and q/3 > f. So **Im(μW) > 0 on the closed second quadrant** (off the real axis).

The scalar side has arg x_λ between 0 and π − arg μ there (it is a positive combination of terms 1/(B + A/u),
u = −μ). A root of −W = x_λ would give arg(μW) between arg μ − π and 0, that is Im(μW) ≤ 0. Contradiction. The
negative real axis is handled by `PROOF.md` §5 alone: there x_λ > 0 and 0 < W < 3R/q. So this proof does not use
the representation theorem. ∎

*Check (`proof2_checks.py`).* Ten geometries, 4,200 points: a₁ > 0 and j > 1/3 everywhere (smallest j 0.3666),
P > 0 everywhere, the formula exact to rounding.

## 3. The criterion at any wall radius

The argument of §2 uses R < r\* only to get P > 0. So, for Λ ≤ 0 and α in the window:

> if Im(μW) > 0 for Re μ ≤ 0 < Im μ, and 0 < W < ∞ on the negative real axis, the cavity is LMS-stable.

This needs R ≠ r\*, W defined (b(R) ≠ 0 and f + qm ≠ 0), and μ = 0 treated separately as in `PROOF.md` §6a.

This is weaker than the "Re W > 0" criterion of `WALL.md` and is the one the numerics support beyond r\*.

## 4. Beyond r\*

The system has an apparent singularity at r\*: the solution is analytic there, with c = (μr\*² − 2f)b/2. The
integrals I₁ and J become Hadamard finite parts, k is negative, and neither a₁ nor j keeps a sign.

`ads_beyond.py`, `ads_cases.py` (integration around r\* in the complex r-plane):

- **Stable AdS cavities beyond r\*** (r_h = 0.55, 0.58, 0.6, 1, 2; R/r\* from 1.03 to 10; 16 geometries): P > 0 at
  all 210 points of the second quadrant in each, and W is positive and nearly constant on the negative axis.
- **Unstable cavities** (AdS r_h = 0.3; flat R = 1.6): P ≤ 0 at a few points, and W has a pole or a negative
  stretch on the negative axis. Far out (R/r\* = 6 for r_h = 0.3; flat R = 3) the sampled P is positive again
  although the cavity is unstable: the negative stretch of W is narrow and the grid misses it.
- **Im W has no fixed sign beyond r\*** (a fraction 0 to 0.7 of the points have Im W < 0). The Nevanlinna argument
  of `PROOF.md` cannot be continued.

Two cases where P > 0 follows from signs alone:

- (α) a₁ ≥ 0 and j > f/q;
- (β) a₁ ≤ 0 and j < 1/3.

They hold at 50–100 % of the sampled points, depending on the geometry, and at all points only far from r\*. The
rest need a quantitative bound that I do not have.

For real μ ≤ 0 the Riccati flow beyond r\* is a dichotomy. Either b reaches zero first, after which m > 0 for good
and W stays positive; or m first rises through the pole value, and W is negative on an interval of wall radii.
Large black holes (3r_h² ≥ ℓ²) follow the first branch in every case computed; small ones follow the second. A
barrier that separates the two for all μ ≤ 0 is what is missing on the real axis.

## 5. What happens at r\*

- At R = r\* the wall's extrinsic curvature is proportional to its metric, m equals (μr\*² − 2f)/2 exactly, and
  **W = R/f for every μ**.
- To first order in R − r\*, W = const + ε/(μ − 2s) with ε ∝ (R − r\*) and s = 1/ℓ². Inside r\* the residue has the
  sign of a Nevanlinna function for −W. Outside it has the opposite sign.
- So beyond r\* the kernel of −W has exactly one negative square (the finite part subtracts a rank-one term): −W
  is a generalised Nevanlinna function of class N₁, with one pole of the wrong sign born at μ = 2/ℓ², and one zero
  just above it.
- In flat space that pole is born at μ = 0 and moves onto the negative axis: every cavity beyond York's radius is
  unstable. In AdS it is born at a positive μ, and the cavity stays stable until the pole reaches μ = 0, which is
  the thermodynamic transition (the pole of W at μ = 0). For large AdS black holes it never does.

This suggests a proof by tracking that one pole and zero in R, using the factorisation of N₁ functions. I showed
that if both stay real and positive with the zero above the pole, no eigenvalue can enter the left half-plane. I
could not show that they stay real.

## 6. Status

**New here:** identity (E1); the monotone quantity and j > 1/3; the formula for Im(μW); the second proof; the
criterion of §3; W ≡ R/f at r\*; the birth of the sign-reversed pole at 2/ℓ².

**Open:** stability for AdS cavities with R > r\*.

**Caveats:** as in `PROOF.md` §8. The class-N₁ statement of §5 is a sketch. The numerics beyond r\* use grids that
do not resolve narrow features near the real axis.
