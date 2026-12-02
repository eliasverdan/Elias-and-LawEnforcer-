# What happens at α = −1 when the cone angle is free

*12 November 2026, after `CONE.md`. Written by the main session. **Refereed the same day**
(`referee/REFEREE_ALPHA_2026-11-12.txt`): three MUST findings and six SHOULD, all applied
(`referee/DISPOSITIONS_ALPHA_2026-11-12.txt`). The first version explained the effect as one direction, the cone
angle, turning negative; that explanation was wrong and is withdrawn. The text before the referee is kept as
`referee/ALPHA_pre_referee_2026-11-12.md`. Four dimensions, static spherical sector, Λ ≤ 0.*

## Result

`CONE.md` left one thing unexplained. With the cone angle free, the LMS count was off by one for α below a value
that crept toward −1 as the gauge directions were resolved more finely.

**What is established.**

1. **α = −1 is where the DeWitt metric degenerates on the (τ, r) block.** With the sphere component zero, the
   density a² + b² + λ(a + b)² has a null direction a = b exactly at λ = −1/2. Any lapse perturbation can be
   dressed by a gauge direction into that form. Its minimised DeWitt norm is positive above α = −1 and negative
   below. This is not special to the cone angle: lapses that vanish at the bolt do the same.
2. **In the family of `CONE.md` §3, with equal polynomial spaces, the DeWitt metric on the slice gains exactly one
   negative direction below a threshold that tends to −1 from below.** The referee's bisected values are −1.0001
   to −1.0017 at n = 40 in 24 cases, never above −1, and one direction only down to α = −1.99. This is numerical.
   It is not derived.
3. **The statement that survives refinement is about one eigenvalue.** In that family one real eigenvalue of the
   LMS operator follows μ ≈ C(1 + λ)/(1 + 2λ): positive above α = −1, a pole at −1, negative below (referee). So
   below −1 the LMS operator on the cone-inclusive space has an eigenvalue with Re μ ≤ 0, on stable and unstable
   saddles alike.
4. **The action is invariant under the logarithmic gauge directions** that the dressing needs. I had assumed
   this; the referee computed it (residual at most 4·10⁻¹¹).

**What is not established.**

- That the excess is one, or absent when the lapse is tied, outside that family. The referee found truncations
  where it is not: with unequal lapse and trace spaces the excess below −1 is larger, and with a few functions
  concentrated at the bolt added to the field space a second negative direction appears at α ≤ −1.9, in the tied
  truncation too.
- Any derivation of the index. "The failure below −1 is not a matter of the approximation" was too strong: the
  degeneration of the metric at −1 is exact, and the count that follows from it depends on the family.

So the conclusion of `CONE.md` stands in a weaker form: the comparison of the LMS contour with the canonical one,
with the cone angle free, works for α in (−1, −1/2) in the family tried, and below −1 it fails there because of
the degeneration in item 1.

| step | status |
|---|---|
| G degenerate on the (τ, r) block at α = −1; dressed lapse norm changes sign there | exact locally (§1); checked in four geometries |
| Logarithmic profile of the dressing, slope θ/(4(1 + λ)) | confirmed: ratio 1.000, range 0.996 to 1.001, one case 0.986 |
| Q invariant under logarithmic gauge directions | checked by the referee |
| Excess of exactly one below a threshold tending to −1 | numerical, equal polynomial spaces only |
| One eigenvalue with a pole at α = −1 | numerical (referee), converging in n |
| The explanation "one direction, the cone angle" | **withdrawn** |
| Whether the tied failure at α ≤ −1.9 in enriched truncations touches the proved theorems | examined in `TIED.md` (unrefereed): a truncation artefact; it does not. [Corrected 13 Nov 2026 after the referee read of `TIED.md`: examined in `TIED.md` (refereed 13 Nov): numerically a truncation artefact whose onset moves toward α = −2 under refinement; not proved; the theorems do not depend on it. Not "spectral pollution" and not "disappears under refinement"; see `TIED.md` and `referee/DISPOSITIONS_TIED_2026-11-13.txt`.] |

`cone_alpha.py` 4 of 4; `cone_alpha2.py`, `cone_alpha3.py`: limits and the check of the referee's main finding.

## 1. The local calculation, corrected

Near the bolt write x = r − r_h, so f′/f ≈ 1/x, and a gauge parameter as ξ = x g(x). The gauge direction is
(g, g + u, O(x)) with u = 2x g′, and

> G(gauge) = (1 + λ) ∫ (2x g′)² dx ≥ 0,

after one integration by parts whose boundary term x g² vanishes at the bolt for g growing slower than x^(−1/2).
Globally the referee gives an identity: G(gauge ξ) = 12s ∫ r²ξ²/f dr + 4(1 + λ) ∫ ((r²ξ)′)²/r² dr.

Add a lapse a to a gauge direction, with the sphere component neglected. The density is

> (a + g)² + (g + u)² + λ(a + 2g + u)²,   which at λ = −1/2 is exactly ½(a − u)².

So at α = −1 every lapse has a dressing with zero norm: take 2x g′ = a. The dressed perturbation is then a pure
(τ, r)-trace, a + g in both components, and for general λ its norm is (2 + 4λ) ∫ (a + g)²: positive above −1,
negative below. In the near-bolt model the reduced form on lapses is exactly (1 + 2λ)/(1 + λ) times a positive
form (referee).

When the lapse does not vanish at the bolt, g is logarithmic: for smooth data with a − b = θ there, the minimiser
is ~~g = −θ ln x/(4(1 + λ))~~. [Corrected 13 Nov 2026 after the S2 referee read: the log dressing is g = +θ ln x/(4(1+λ)); see standalone_papers/S2_lms_contour/REFEREE_S2_2026-11-13.txt.] That slope is what my first version tested, and it is right. What it does not show is
that only this direction changes sign.

Three corrections to the first version:

- The number a₀²ℓ[(1 + λ) − 1/(4(1 + λ))] was for gauge directions confined to (0, ℓ). It is an upper bound. Its
  sign change at −1 is right; reading the index off it was not. The same confined model gives a 2×2 determinant
  changing sign at α = −4/3, which is an artefact of the confinement.
- "a − b at the bolt vanishes only at α = −1, so the dressed direction is smooth there" was wrong. Once the lapse
  diverges logarithmically the change of the proper angle is (a − b)/2 + x a′, and on the dressed direction
  a − b + 2x a′ = θ at every α.
- The logarithmic directions are legitimate only as limits in the DeWitt norm of smooth ones; the perturbation
  a ~ ln x is not pointwise small. And θ is a point value, not continuous in that norm, so tied fields are dense.
  An index difference between tied and free is therefore a statement about families of truncations.

In D dimensions the same local calculation gives λ = −1/2 again (referee): it is the trace-reversal value,
G(h, h) = h·h − ½(tr h)², and the reason is the degeneration on the two-dimensional (τ, r) block, not a
coincidence.

## 2. Checks

`cone_alpha.py`, on the low-resolution fields of `CONE.md` §3 (n = 6), with polynomial and logarithmic gauge sets.

- **A1** G is positive on every gauge set used (now also the identity of §1).
- **A2** The α below which the negative index exceeds n + 1: polynomial gauge sets give none, −1.38, −1.11, −1.03
  at M = 6, 12, 24, 48 (flat R = 1.2); four logarithmic directions give −1.01 to −1.06 in six geometries.
- **A3** Tied, smooth gauge only, these spaces: the index is n + 1 at every α, 450 cases.
- **A4** The dressed lapse has logarithmic slope θ/(4(1 + λ)) times 1.000.

`cone_alpha2.py`: the index threshold at n = 3, 6, 12, 20 on a grid of step 0.005 reaches −1.005 (flat R = 1.2,
flat R = 2, AdS (0.3, 1)) and −1.010 (AdS (1, 4)); a single lapse concentrated within ε of the bolt changes sign
at an α tending to −1 (−1.0025 at ε = 1/100, flat R = 1.2).

`cone_alpha3.py`, my check of the referee's main finding (n = 12, well-resolved gauge set, four geometries): the
reduced form on the lapse block alone has no negative direction at α = −0.98 and −1.00, 7 to 11 of 13 at −1.02,
and 13 of 13 at −1.9. Lapses vanishing at the bolt: 0 of 12, then 6 to 11, then 12 of 12. So the sign change is a
property of all lapses.

The referee reproduced A2 to A4 and the limits with independent code, and found the author's conditioning choices
harmless.

## 3. What it means

- With the cone angle free, α = −1 divides the window. Above it the comparison of `CONE.md` §3 works in the family
  tried. Below it the LMS operator there has one eigenvalue of the wrong sign, coming through a pole at −1.
- On smooth fields the proved theorems (`PROOF.md`, `ADS2.md`, `UNSTABLE.md`) cover the whole window and are not
  affected by anything derived here. One thing should be looked at: the referee's tied truncation with
  bolt-concentrated functions has a bad eigenvalue on a stable saddle at α ≤ −1.9. It may be a truncation effect
  (the eigenvalue is huge and negative). **Examined later on 12 Nov in `TIED.md`:** it is. ~~The eigenvalue does not
  converge and disappears when the field space is refined, while the physical spectrum stays on the engine's
  values to six digits.~~ [Corrected 13 Nov 2026 after the referee read of `TIED.md`: not "spectral pollution" and
  not "disappears under refinement"; numerically a truncation artefact whose onset moves toward α = −2; see
  `TIED.md` and `referee/DISPOSITIONS_TIED_2026-11-13.txt`.] The eigenvalue enters from μ = −∞ at a
  truncation-dependent onset α*_V, and its onset moves toward α = −2 as the field space is refined (from about
  −1.87 at degree 6 to between −1.990 and −1.995 at degree 30); no truncation run is clean on the whole window,
  while the low spectrum stays on the engine's values to about 10⁻⁵. This is numerical evidence, not proof.
- The counts depend on how the lapse and trace spaces are matched. That is the same lesson as in `CONE.md`: a scan
  over one family is not a statement about all.

## 4. Not done

1. No derivation of the index, of the pole, or of the constant C.
2. The joint limit with unequal lapse and trace resolution.
3. How the tied failure at α ≤ −1.9 sits with the theorems. [Updated 13 Nov 2026: examined in `TIED.md`
   (refereed 13 Nov): numerically a truncation artefact whose onset moves toward α = −2 under refinement; not
   proved; the theorems do not depend on it. See `referee/DISPOSITIONS_TIED_2026-11-13.txt`.]
4. The canonical contour in the referee's enriched truncations.
5. D-dimensional numerics.
