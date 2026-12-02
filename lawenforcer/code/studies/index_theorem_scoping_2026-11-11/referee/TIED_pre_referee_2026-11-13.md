# The tied truncation with a bad eigenvalue: a truncation artefact

*12 November 2026, after the referee report on `ALPHA.md`. Written by the main session; **not refereed**. Four
dimensions, static spherical sector, Λ ≤ 0.*

## The question

The referee of `ALPHA.md` (finding M2(a)) found a truncation of *smooth* fields in which the LMS operator has one
eigenvalue with Re μ ≤ 0 on a *stable* saddle, for α ≤ −1.9. The field space was the family of `CONE.md` §3 with
the lapse tied to g_rr at the bolt, polynomials up to degree 6, and two functions concentrated at the bolt,
(r − R) exp(−x/εL) with ε = 1/100 and 1/1000. `PROOF.md` and `ADS2.md` say the continuum operator on smooth fields
has no such eigenvalue. Neither the referee nor I had looked at how the two fit together.

## Verdict

**It is spectral pollution. It does not touch the theorems.**

1. **Reproduced**, with my own code: one eigenvalue with Re μ ≤ 0 at α = −1.9 and −1.97, in the flat cavity
   R = 1.2 r_h and in AdS (r_h, R) = (1, 4). None at α = −1.5 or −1.8.
2. **It does not converge.** Its value moves by orders of magnitude with details that should not matter: −8182
   and −517 at the two α; −4214, −587, −517 as the gauge set grows; −6027 or −33 with one exponential instead of
   two; −2170 with polynomials up to degree 12.
3. **It disappears under refinement.** With polynomials up to degree 20 or 30 it is gone, at both α and in both
   geometries (at α = −1.9 already at degree 12). With five exponentials spanning ε = 1/10 to 1/1000 it is gone.
4. **The physical spectrum is unaffected throughout.** In every variant, with or without the bad eigenvalue, the
   lowest positive eigenvalue equals the engine's lowest physical eigenvalue to six digits (0.582895 and 0.173475
   in flat space; 1.703284 and 1.703326 in AdS).
5. **The engine, a different truncation, has no eigenvalue with Re μ ≤ 0** at α = −1.5, −1.9, −1.97 on these
   saddles.

A genuine eigenvalue of the continuum operator would settle to a value as the truncation is refined. This one
wanders and then vanishes while everything else stays put.

Why it can happen: the LMS operator is G⁻¹Q with G indefinite. For such a problem a finite truncation is not
guaranteed to approximate the spectrum from one side, and a field space that is rich in one place and poor
elsewhere can produce stray eigenvalues. Below α = −1 there is an extra reason, from `ALPHA.md`: every lapse
direction, dressed by a gauge direction, has negative DeWitt norm there, so the count of negative directions of G
depends delicately on how well the gauge set resolves each field. Two sharply concentrated functions with a
polynomial gauge set are exactly that situation.

## What was run

`tied_check.py` (`tied_check_log.txt`, `tied_check_ads_log.txt`). The form is the cone-inclusive density of
`cone_repair.py`, rewritten in x = r − r_h so it is exact at the bolt, and evaluated on functions given by their
derivatives, so non-polynomial fields are allowed.

- *Validation.* York's tangent gives ½ I″(δr_h)² to 2·10⁻¹³ (flat) and 2·10⁻¹¹ (AdS). The plain polynomial family
  has no bad eigenvalue.
- *Refinements at α = −1.97 and −1.9, tied:*

  | variant (flat R = 1.2, α = −1.97) | bad eigenvalue | lowest positive |
  |---|---|---|
  | P₆ + 2 exponentials, gauge M = 60 (the referee's case) | −517 | 0.17347 |
  | P₁₂ + 2 exponentials | −2170 | 0.17347 |
  | P₂₀ + 2 exponentials | none | 0.17347 |
  | P₃₀ + 2 exponentials | none | 0.17347 |
  | P₆ + exponential 1/100 only | −6027 | 0.17347 |
  | P₆ + exponential 1/1000 only | −33 | 0.17347 |
  | P₆ + 3 exponentials (1/10, 1/100, 1/1000) | −818 | 0.17347 |
  | P₆ + 5 exponentials (1/10 … 1/1000) | none | 0.17347 |
  | P₆ + 2 exponentials, gauge M = 20 / 40 / 60 | −4214 / −587 / −517 | 0.17347 |

  The AdS case behaves the same way (−275, −744, none, none along the first four rows; lowest positive 1.70333).

## Limits

1. This is numerical evidence that the eigenvalue is spurious, not a proof. The theorems do not need it: they are
   statements about the continuum operator, proved by other means and refereed.
2. I also added gauge directions concentrated at the bolt, to resolve the exponentials. My conditioning cutoff
   discarded all but one or two of them, so that test says little; the bad eigenvalue was unchanged in it.
3. Two geometries, two values of α. The referee's variant with three exponentials and degree 12 was not rerun.
4. Not refereed.
