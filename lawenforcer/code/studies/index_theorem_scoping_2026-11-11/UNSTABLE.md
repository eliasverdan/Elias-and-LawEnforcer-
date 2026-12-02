# The unstable side: exactly one negative eigenvalue

*12 November 2026, after `ADS2.md`. Written by the main session. **Refereed the same day** (`referee/REFEREE_UNSTABLE_FP_2026-11-12.txt`):
no MUST finding; three SHOULD and three COULD items applied (`referee/DISPOSITIONS_UNSTABLE_FP_2026-11-12.txt`). The text before the
referee is kept as `referee/UNSTABLE_pre_referee_2026-11-12.md`. Four dimensions, static spherical sector, Λ ≤ 0.
Nothing outside this folder was changed, and nothing was committed.*

## Result

Notation as in `ADS2.md`. Recall I″ is the second derivative of York's reduced action; I″ < 0 means negative heat
capacity. In AdS that is a wall beyond the zero-mode radius R_z of a small black hole; in flat space it is a wall
beyond r\* = 3r_h/2.

> **Theorem C.** Let Λ ≤ 0, α in the window, and I″ < 0. Then the LMS operator has exactly one eigenvalue with
> Re μ ≤ 0. It is real and negative.

With `PROOF.md` and `ADS2.md` this completes the statement in this sector:

> **Corollary.** For every wall radius, the number of eigenvalues of the LMS operator with Re μ ≤ 0 is 0 if I″ > 0
> and 1 if I″ ≤ 0, for every α in the window. At the marginal radius I″ = 0 that one eigenvalue is the zero mode
> μ = 0 (§3a). The LMS rule and thermodynamic stability agree in both directions.

Nothing enters from −∞ as the wall moves: that possibility, left open in `ADS2.md` §7 item 3, is excluded.

The two referees expected this step to need an estimate of the secular function at large negative μ. It does not.
It needs one lemma about the radial flow.

| step | status |
|---|---|
| Lemma W: for μ negative enough, b vanishes between r\* and the wall | proved (§1); 18 trajectories checked, and 51 more by the referee |
| The pole θ < 0 of m(·; R) exists | follows from Lemma W and the down-set lemma of `ADS2.md` |
| AdS beyond R_z: exactly one negative eigenvalue | proved (§2) |
| Flat space beyond r\*: exactly one negative eigenvalue | proved (§3) |
| The marginal radius I″ = 0: only the zero mode | §3a (the referee's argument, one line from Theorem B) |
| No complex eigenvalue with Re μ ≤ 0 | Theorem A of `ADS2.md` (refereed) |

`unstable_checks.py`: 3 of 3 checks pass.

## 1. Lemma W

Put m_b(r) = (μr² − 2f)/2, the value m takes at r\*, and d = m − m_b. Let R > r\* and

> Λ_R = ∫ from r\* to R of |Δ|/(f r) dr.

**Lemma W.** If μ < −max(2/r_h², 2/(r\*² Λ_R)), then b(r; μ) vanishes at some r in (r\*, R).

*Proof.* Write x = |μ|r²/2, so m_b = −(f + x), and E = |μ|r² + 2f = −2m_b.

*(i) d > 0 on (r_h, r\*).* The Riccati equation gives, on d = 0,
d′ = Δ[(f+x)² − x]/(f r). Inside r\*, Δ > 0, and x ≥ |μ|r_h²/2 > 1, so (f+x)² > x and d′ > 0 there: d cannot fall
through zero. At the bolt m = −1 and m_b = −|μ|r_h²/2 < −1, so d starts positive.

*(ii) d < 0 just beyond r\*.* The solution is analytic at r\* and b(r\*) ≠ 0 (`ADS2.md` §3), so m is analytic
there with d(r\*) = 0, and d = C t + c₂t² + … in
t = r − r\*. The equation for d has the form d′ = d/t · (1 + O(t)) + Δ·γ(r) + O(d), with γ = [(f+x)² − x]/(f r) > 0
and Δ = −κ₀t + …, κ₀ = 2/r\*. Matching powers: if C = 0 then c₂ = −κ₀γ(r\*) < 0, which makes d negative on both
sides, against (i). So C ≠ 0, and by (i) C < 0. Hence d < 0 for small t > 0.

*(iii) d stays negative until b vanishes.* Beyond r\*, Δ < 0 and f > 1/3, so (f+x)² > x and on d = 0 the same
formula gives d′ < 0: d cannot rise through zero.

*(iv) The flow of n = b/c.* While m < m_b < 0 we have −2/E < n < 0, and the Riccati equation for n reads, beyond
r\*,

> n′ = |Δ|/(f r) + |n| p/(f r) + (|n|/(r|Δ|)) (2 − E|n|),   p = r f′ > 0.

All three terms are non-negative, so n′ ≥ |Δ|/(f r). At r\*, n = −2/E(r\*) ≥ −2/(|μ|r\*²). So n reaches 0, that is
b vanishes, before the radius at which ∫|Δ|/(f r) dr equals 2/(|μ|r\*²), which is inside (r\*, R) by the
hypothesis on μ. ∎

Nothing here uses s > 0, and nothing uses I″ < 0: b vanishes for stable cavities too. The hypothesis is sufficient
only. The referee measured the true threshold θ at 0.16 to 0.49 of the bound in 17 geometries; between θ and the
bound steps (i) and (iii) can fail while b still vanishes.

## 2. AdS beyond the zero-mode radius

Let s > 0, 3s r_h² < 1 and R > R_z. By `ADS2.md` §§3–4:

- the set B_R of μ ≤ 0 for which b vanishes before R is a down-set, (−∞, θ) or empty;
- 0 is in A_R (the μ = 0 solution has crossed m_p), so 0 is not in B_R;
- beyond R_z there is at most one negative eigenvalue, and it lies above θ if θ exists.

By Lemma W, B_R is not empty. So θ = sup B_R exists, and θ < 0 because A_R is open, contains 0 and is disjoint
from B_R. As μ increases to θ the zero r₀(μ) of b increases
to a limit ρ ≤ R; ρ < R would put θ in the open set B_R, so ρ = R and b(R; θ) = 0: θ is a pole of m(·; R).

On (θ, 0) there is no other pole, Z = (m + 1/3)/(μ − 2s) is continuous and strictly decreasing, and Z → +∞ as
μ → θ⁺ (a decreasing function with a pole). At μ = 0, m(0; R) > m_p gives Z(0) < Z_p(0) = Z_λ(0⁻). Z_λ is
continuous, positive and bounded by Z_p(0) on (θ, 0). So Z − Z_λ changes sign: there is a root, and it is an
eigenvalue (the reduction Z = Z_λ ⇔ −W = x_λ is an equivalence for μ < 0). By `ADS2.md` it is the only one in
(θ, 0), and below θ there is none. The point μ = θ itself is not an eigenvalue: there b(R) = 0 and c(R) ≠ 0, so
the wall determinant μR(b + 3c)φ = 2φ′(f b + q c) would need 3μR = 2qΦ, and Φ > 0 (L < 0), q > 0, μ < 0. By
Theorem A there is no complex eigenvalue with Re μ ≤ 0. μ = 0 is an eigenvalue only at R = R_z. ∎

## 3. Flat space beyond r\*

Let s = 0 and R > r\* = 3r_h/2. Then I″ < 0 for every such R. For μ < 0 the structure of `ADS2.md` §3 holds with
strictness supplied by μ < 0 instead of s > 0: m(r\*) = μr\*²/2 − 1/3 < m_p(r\*), and
(m − m_p)′ = rμ/Δ > 0 on m = m_p. So events (A) and (B) are exclusive, A_R and B_R are open and disjoint in
(−∞, 0), and B_R is a down-set.

Three facts at μ = 0:

- b(R; 0) ≠ 0. With δm = 1 the closed form of `ADS2.md` §5 gives
  b = −2(ρ³ − 2ρ² − 2ρ + 6)/(3 r_h ρ³), ρ = r/r_h, and the cubic is positive for ρ ≥ 1 (its minimum is about 1.73).
- m(R; 0) > −1/3. From the same closed form,
  m + 1/3 = 2(2ρ − 3)(ρ² + ρ + 1)/(3(ρ³ − 2ρ² − 2ρ + 6)), positive for ρ > 3/2. (It is also the identity
  y − (μ − 2s) ∂m/∂μ = −K₃/(k b²) behind `ADS2.md` §1 at μ = 2s = 0, with k < 0.)
- Hence μ = 0 is not an eigenvalue (that needs m(R; 0) = −1/3). And since the cubic is positive for all ρ ≥ 1,
  b(r; 0) ≠ 0 on the whole of [r\*, R]; by continuity on this compact interval b(·; μ) has no zero on [r\*, R]
  for small |μ|. (The referee's correction: a zero of b *before* the wall is what has to be excluded, not one at
  it.)

By Lemma W, B_R is not empty; by the last point its upper end θ is strictly negative, and as in §2 it is a pole of
m(·; R). On (θ, 0):

- Z = (m + 1/3)/μ is strictly decreasing, from +∞ at θ⁺ to −∞ at 0⁻ (the numerator tends to a positive number);
- Z_λ = |Δ| x_λ/((18R + 6q x_λ)(−μ)) is positive and strictly increasing, since x_λ is positive and increasing
  and so is 1/(−μ).

So Z − Z_λ is strictly decreasing from +∞ to −∞: exactly one root. Below θ every μ is in B_R, where m > 0 and
W > 0: no root. At μ = θ there is no root either, by the same line as in §2 (3μR = 2qΦ is impossible). With
Theorem A, exactly one eigenvalue with Re μ ≤ 0. ∎

This also proves statement A′ of `NOTE.md` in this sector without the index theorem, and with the count.

## 3a. The marginal radius

I″ = 0 is R = R_z in AdS (3s r_h² < 1) and R = r\* in flat space. There μ = 0 is an eigenvalue and it is the
only one with Re μ ≤ 0. This is the referee's observation; neither Theorem B (R < R_z) nor Theorem C (I″ < 0)
states it.

- *Flat, R = r\*.* `ADS2.md` §2 (the factorised condition at r\*) with `PROOF.md` §6a.
- *AdS, R = R_z.* The third case of the proof of Theorem B goes through with Z(0) = Z_p(0) in place of
  Z(0) < Z_p(0): a negative root μ_r would give Z(0) < Z(μ_r) < Z_p(μ_r) < Z_p(0), still a contradiction. The first
  two cases cannot occur because m(R_z; 0) = m_p is finite. Complex eigenvalues are excluded by Theorem A.

The engine at the marginal radius (referee's run, α = −0.55 and −1.95, one flat and two AdS cases): the lowest
eigenvalue has modulus 10⁻¹¹ or less and the next is positive.

## 4. Checks

`unstable_checks.py` (`unstable_checks_log.txt`):

- **U1** Lemma W on 18 trajectories (nine geometries, flat and AdS, wall from just beyond r\* to several r\*; μ at
  1.02 and 3 times the bound): d > 0 inside r\*, d < 0 beyond it until b vanishes, n′ above the stated bound, and b
  vanishes before the wall, in every case.
- **U2** Seven unstable cavities (four AdS, three flat), three values of α, 21 cases: m(·; R) has exactly one
  pole θ on the negative axis; the wall determinant has exactly one root in (θ, 0) on a 500-point grid; that root
  equals the engine's single negative eigenvalue to six digits in every case (for example −5.790579 against
  −5.790579). The pole can sit very close to the eigenvalue (θ = −6.0979, root −6.0895) or far from it
  (θ = −179.3, root −1.48).
- **U3** Flat space at μ = 0: the cubic has minimum 1.7317 on ρ ≥ 1, and m + 1/3 > 0 at six radii beyond r\*.

The referee's independent numerics (own solvers, the engine, and the argument principle on the left half-disc):

- Lemma W held on 51 of 51 trajectories (17 geometries, μ at 1.0001, 1.3 and 3 times the bound).
- The count of eigenvalues with Re μ ≤ 0 was 1 on all 25 unstable cavities and 0 on all 8 stable controls, at
  α = −0.55, −1.0 and −1.95, from walls 0.07 % beyond the marginal radius to R = 150 r_h. The far walls (flat
  R = 40 and 150, AdS R = 30) were redone at α = −0.55 and −1.95 only, with a pole-free determinant, because there
  the eigenvalue sits within 10⁻¹⁴ to 10⁻⁴ of the pole θ.
- As R grows in flat space the eigenvalue and the pole both tend to −0.7677/r_h², the Gross–Perry–Yaffe value
  −0.19/M².

## 5. What is not proved

1. Simplicity of the eigenvalue as a zero of the secular function (algebraic multiplicity one). The strict
   monotonicity of Z − Z_λ makes a double root impossible in the Z-form; I have not connected that to the
   multiplicity of the operator's eigenvalue.
2. Everything listed in `PROOF.md` §8 and `ADS2.md` §7 apart from the two items closed here: diagonalisability,
   other dimensions, other sectors.
3. The referee re-derived Lemma W's steps (i)–(iv) by hand and symbolically and found no error. Not checked by
   the referee: α closer to the ends of the window than −0.55 and −1.95, and walls closer to the marginal radius
   than 0.07 % other than the marginal radius itself.
