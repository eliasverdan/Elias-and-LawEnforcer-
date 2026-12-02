# The cone-angle repair

*12 November 2026, after the referee report on `FIRST_PRINCIPLES.md`. Written by the main session. **Refereed the
same day** (`referee/REFEREE_CONE_2026-11-12.txt`): one MUST finding, which reversed the headline, and eight
SHOULD; all applied (`referee/DISPOSITIONS_CONE_2026-11-12.txt`). The text before the referee, whose verdict was
wrong, is kept as `referee/CONE_pre_referee_2026-11-12.md`. Four dimensions, static spherical sector, Λ ≤ 0, one
loop. Nothing outside this folder was changed, and nothing was committed.*

## Verdict

The referee of `FIRST_PRINCIPLES.md` found that the canonical (lapse-imaginary) contour could not be compared with
the LMS contour in any truncation then exhibited, because the lapse is tied to g_rr at the bolt. The suggested
repair was to untie them: integrate over the cone angle.

**The repair works, in finite truncations.**

1. **The canonical side, exactly.** With the conical singularity included the action is linear in the lapse with
   no condition at the bolt. There are then finite, exactly gauge-invariant truncations in which the constraint
   surface modulo gauge is York's line and nothing else, with York's Hessian. In them the canonical contour is
   admissible if and only if I″ > 0.
2. **Both contours, in one truncation.** In the family found by the referee (§3) the canonical contour and the LMS
   contour are both admissible when I″ > 0, and neither is when I″ < 0. For α between −1 and −1/2 this held in
   every member tried. So there the lemma of `FIRST_PRINCIPLES.md` §5 applies: the two contours give the same
   holomorphic Gaussian integral. The referee built both planes in 36 cases and found the integrals equal to
   10⁻¹².
3. **A limit on it for α < −1.** If the gauge directions are resolved much more finely than the fields, the LMS
   count is off by one for α below a value that tends to −1 from below. The extra direction is absent when the
   lapse is tied, so it is the cone angle. Its sign under the DeWitt metric has not been derived.
4. **My first version of this note said the opposite of item 2.** It found no truncation with both contours, and
   blamed a counting mismatch. That was a property of *product* truncations (independent function spaces for g_ττ,
   g_rr and the sphere), not of the contours. §4 keeps what is correct in it.

This is still **not a first-principles derivation of the conformal rotation**, and not a continuum statement. It
removes one of the six obstacles of `FIRST_PRINCIPLES.md` §6 at the level of finite truncations: the bolt. The
limit of infinitely many modes, the phase i^k, the endpoint factors, the calibrated starting point, and everything
beyond one loop and outside this sector are as they were.

| step | status |
|---|---|
| Cone-inclusive action: linear in the lapse, no tie at the bolt | exact (§1); re-derived by the referee |
| On tied fields it is the engine's Hessian | checked: (16/P) × this form, constant to 10⁻¹¹ |
| A truncation whose constraint surface modulo gauge is York's line | proved (§2); York's Hessian to 7·10⁻¹³ |
| Canonical contour admissible there iff I″ > 0 | follows; planes built in 24 cases |
| A truncation in which both contours are admissible iff I″ > 0 | **found by the referee** (§3); rebuilt here, 16 of 16 stable and 8 of 8 unstable at seven α |
| Same, for α < −1 with an over-resolved gauge set | **fails by one unit**; cause identified numerically, not derived |
| Product truncations | LMS contour not admissible near α = −1/2 whenever the canonical one is (§4): 0 of 64 |
| The continuum limit | not taken |

`cone_repair.py`: 9 of 9 checks pass. `cone_iso.py`: the rebuild of the referee's family. `cone_scan.py`,
`cone_scan2.py`: the scans of product truncations.

## 1. The action with the cone included

For ds² = N² dτ² + h² dr² + ρ² dΩ² with coordinate period P, N(r_h) = 0 and Dirichlet data at the wall, the
Einstein–Hilbert action with the Gibbons–Hawking–York term and the curvature of the conical singularity at the
bolt is

> I = −π ρ(r_h)² − (P/4) ∫ N 𝓗 dr − P [N ρ ρ′/h] at R,
>
> 𝓗 = −4ρρ″/h + 4h′ρρ′/h² − 2ρ′²/h + 2h + 6s hρ².

The bolt term of the smooth action, 2ΘA with Θ = P N′/h the proper angle, cancels against the cone's 2(2π − Θ)A.
What is left is −A/4, whatever the slope of the lapse. So:

- I is linear in N everywhere, and nothing ties N′(r_h) to h(r_h).
- 𝓗 = 2h d/dr[r(1 − h⁻²) + s r³] in the gauge ρ = r. On 𝓗 = 0, h⁻² = 1 + s r² − m/r with m free, and
  I = β_wall E(m) − A(m)/4 for every lapse: York's reduced action, with no smoothness condition.

At second order, with N² = f(1 + a), h² = (1 + b)/f, ρ² = r²(1 + c):

> Q = (P/4) ∫ a 𝒞[b, c] r² dr + Q̃(b, c),

with 𝒞 the constraint of `FIRST_PRINCIPLES.md` §2, no a² term, and **no boundary term at the bolt**. The exact
relation to the smooth Hessian of the 15 Oct engine is (the referee's form)

> engine Hessian = (16/P) Q − r_h(1 + 3s r_h²) (a(r_h) − b(r_h)) c(r_h).

On tied fields the second term vanishes. The engine's `d2I` is I″/(4π) in units G = 1, so the earlier check
"Hess = 32π d2I/P" and "(16/P) × ½ I″" are the same statement.

*Checks C1, C7.* Symbolically the background density vanishes, there is no a² term, and the lapse-linear density
is exactly (1/4) a r² 𝒞. The first-order part of the action vanishes to 2·10⁻¹⁰. On tied fields the ratio to the
engine's Hessian is 16/P with spread 10⁻¹¹ over random fields in four geometries, and the DeWitt norms agree to
10⁻¹⁴. The referee re-derived the action from the Riemann tensor.

## 2. A product truncation in which the constraint is imposed exactly

Let q = r f/(r − r_h) = 1 + s(r² + r r_h + r_h²), a positive quadratic. Take

> c = (r − R) p_c,  p_c of degree N−1;   b = p_b/q,  p_b of degree N+2;   a = (r − R) p_a/q,  p_a of degree N+2,

with a(r_h) and b(r_h) independent. Call this space V. The gauge directions with ξ = r(r − r_h)(r − R)η, η of
degree N−2, lie in V; call them W. The form is the continuum Q restricted to V.

**Proposition.** (i) Q is exactly invariant under W. (ii) The truncated constraint, ∫ a 𝒞 r² dr = 0 for every a
in the truncation, holds if and only if 𝒞[b, c] = 0 identically. (iii) The constraint surface modulo W is
one-dimensional, spanned by York's tangent, and Q on it is ½ I″_York (δr_h)² for every lapse.

*Proof.* (i) W consists of true gauge directions and Q is the true form. (ii) r f b = (r − r_h) p_b and
r²f = r(r − r_h) q are polynomials, so 𝒞 r² is a polynomial of degree at most N+2. The multipliers are
(r − R) p/q with p of degree N+2, and (R − r)/q is a positive weight, so the pairing is non-degenerate on
polynomials of degree N+2. (iii) For each c the regular solution of 𝒞 = 0 has (r − r_h) p_b = ∫ from r_h of a
polynomial of degree N+2, so the solution is in V. The c in V vanishing at the bolt are exactly the gauge ones.
The value of Q is `FIRST_PRINCIPLES.md` §3. ∎

*Checks C2, C3, C4.* Eight geometries, N = 8, 12, 16. Gauge residual 2·10⁻¹². The kernel of the constraint has
dimension N, one modulo gauge; the constraint holds pointwise to 10⁻⁹ at worst; the action with a random lapse,
cone angle included, equals ½ I″_York (δr_h)² to 7·10⁻¹³ at worst. The inertia of Q on V/W is
(N+3 + [I″ > 0], N+3 + [I″ < 0]). The referee reproduced all of this with independent code.

**Tied, the same truncation has a second direction**, with negative action on every saddle (eigenvalue against the
L² norm −12.2, −13.8, −14.6 at N = 8, 12, 16 for the flat cavity R = 1.2 r_h). This is the earlier referee's
direction, now in an exactly gauge-invariant truncation. Untying removes it.

**So the canonical contour is admissible in V/W if and only if I″ > 0** (*check C6*: the tilted plane of
`FIRST_PRINCIPLES.md` §4 built explicitly; positive definite in the 15 stable cases, impossible in the 9 unstable
ones).

In this V the LMS contour is *not* admissible for α above an N-dependent value (§4). That is a defect of V as a
truncation of the LMS operator, not of the comparison.

## 3. A truncation in which both contours are admissible

This construction is the referee's. Let S be a finite space of functions vanishing at the wall and free at the
bolt, for instance (r − R) × polynomials of degree n. Take

> V_iso = {(a, 0, 0) : a in S}  +  {(0, φ, φ) : φ in S}  +  span{u₀}  +  W_M,

where u₀ is York's exact tangent (c = (R − r)/(R − r_h), b the regular solution of the constraint) and W_M are the
exact gauge directions with ξ = r(r − r_h)(r − R)η, η of degree below M. The cone angle is free. The metric part
is in the gauge b = c, plus York's tangent, plus gauge directions adjoined as vectors. It is not a product of
function spaces.

Why it works, in the terms of §4: there is no independent g_rr direction, so the negative g_rr block does not
have to be pinned separately; the lapse directions and the pure-trace directions (φ, φ, φ) are both counted by
dim S; and York's tangent, which carries b(R) ≠ 0, sits outside the trace block as one vector.

*Rebuilt here* (`cone_iso.py`, with the machinery of `cone_repair.py`, not the referee's code). Six geometries;
(n, M) = (6, 6), (10, 10), (12, 12), (10, 5), (6, 24); α = −0.51, −0.55, −0.8, −1.0001, −1.2, −1.6, −1.9.

- Gauge residual 10⁻¹² or less. The lapse pairing has full rank n+1. The constraint surface modulo gauge is
  one-dimensional, and the action on it with a random lapse is ½ I″_York (δr_h)² to 2·10⁻¹².
- The negative index of Q is n+1 on a stable saddle and n+2 on an unstable one. The negative index of G on the
  slice is n+1 at every α, when M ≤ n+1.
- **With M ≤ n+1: on the four stable saddles both contours are admissible at all seven α, 16 of 16. On the two
  unstable ones the canonical contour is not admissible and the LMS operator has exactly one eigenvalue with
  Re μ ≤ 0, 8 of 8.**
- The LMS spectrum contains the engine's lowest physical eigenvalue (1.702851, −0.617297 and −5.790579 to six
  digits at n = M = 12), so this is a truncation of the LMS operator and not a different operator.
- With (n, M) = (6, 24) the count is right for α ≥ −1.0001 and off by one at −1.2, −1.6 and −1.9, in all six
  geometries; there the negative index of G is one more than that of Q.

*The referee's runs* (own code): polynomial S with n = 4 to 16, with and without the factor 1/q, M ≤ n: 88 of 88
stable and 44 of 44 unstable, at seven α down to −1.99. Sine and cosine S: both admissible at α = −0.5001 and
−0.55 in 60 of 60, at −1.2 in 55 of 60. Both planes built explicitly in the 36 cases with real truncated spectrum,
including all 24 at α = −0.51 and −0.55: Re Q > 0 on both, and the Gaussian integrals equal to 9·10⁻¹³ up to
orientation. In the other cases the truncated spectrum has complex pairs with positive real part and the LMS plane
was not built. I have not rebuilt the planes; given both are admissible, equality is the lemma.

**The limit for α < −1.** With M ≥ n+2 one eigenvalue with Re μ ≤ 0 appears, first at the bottom of the window.
The failing range grows with M/n: the first failing α is −1.15, −1.06, −1.02 at M = 4n, 8n, 12n (referee). No
failure was found for α ≥ −0.98 in any variant. The tied version of the same truncation has the right LMS count
at every α and M, and no canonical contour. So the extra direction is the cone angle, and on a well-resolved
slice it is G-negative for α < −1. Neither the referee nor I derived this. **Later on 12 Nov: `ALPHA.md` (refereed)** finds the reason for the value −1:
the DeWitt metric degenerates on the (τ, r) block there, and every lapse, dressed by a gauge direction that is
logarithmic at the bolt, changes the sign of its norm at α = −1. That the excess is exactly one is numerical and
holds in this family; it is not derived, and it is not specific to the cone angle. Note that G vanishes on a = b, c = 0
exactly at α = −1 and is negative on it below.

## 4. Product truncations: what fails there, and why

This is what remains of the first version. It concerns truncations V = V_a × V_b × V_c with the gauge directions
that fit.

**(a) Inertia.** In (lapse; y), y = (b, c) modulo gauge, Q = [[0, C], [Cᵀ, Q̃]]. Its negative index is
rank C + (negative index of Q̃ on ker C). The canonical contour is admissible iff Q̃ is positive on ker C.

**(b) The g_rr block is negative definite.**

> Q̃(b, 0) = −(P/8) ∫ (1 + 3s r²) b² dr.

(With u = 1/h and ρ = r the action is −(P/4)∫[2N(1 + 3s r²)/u + (4(rN)′ − 2N)u] dr, and only the first term is
non-linear in u. *Check C4b:* 2·10⁻¹¹.)

**(c) Near α = −1/2 the DeWitt metric is negative only on pure trace.** G = ‖traceless part‖² + (1 + 2α)‖trace
part‖². For α close enough to −1/2 its negative index on V is τ, the number of independent φ with (φ, φ, φ) in V;
on the slice it is at most τ. How close is truncation dependent. In the V of §2 it holds on all of (−1, −1/2).

**(d) Indices.** If G is non-degenerate on the slice and every eigenvalue of G⁻¹Q has Re μ > 0, then Q and G have
the same inertia there (complex pairs and Jordan blocks included). In general a real eigenvalue with μ ≤ 0 changes
neg(Q) − neg(G) by +1 or −1 according to its G-sign, and a complex pair by 0. So the number of eigenvalues with
Re μ ≤ 0 is at least |neg(Q) − neg(G)|, and can exceed it. (The first version said "by one"; the referee
corrected it.)

Consequences for a product truncation:

- Canonical admissible ⇒ ker C contains no pure-b direction, by (b) ⇒ rank C ≥ dim V_b ⇒ neg(Q) ≥ dim V_b.
- LMS admissible for α near −1/2 ⇒ neg(Q) = neg(G) ≤ τ ≤ dim{b in V_b : b(R) = 0}, because a pure-trace
  perturbation has b = c and c vanishes at the wall.
- Both ⇒ every b in the truncation vanishes at the wall, V_b ⊂ V_a ∩ V_c as function spaces, and
  rank C = dim V_b.

Product truncations with their fitting gauge directions do not meet this, because the gauge directions move
b(R). `V_iso` does: the φ block meets the condition, and York's tangent is added as a single vector.

*The scans* (reproduced exactly by the referee). 108 product truncations, 64 on stable saddles, α = −0.55, −1.2,
−1.9: both contours admissible, 0; canonical only, 8; LMS at all three α only, 3; neither, 53.

*In the V of §2* the LMS count is right only below an α that moves with N: −1.36, −1.40, −1.44, −1.50, −1.54,
−1.56, −1.60 for N = 4, 6, 8, 12, 16, 20, 24 (referee). So "right at α = −1.9" was a finite-N statement.

Two statements of the first version are withdrawn or weakened:

- "The second non-gauge c-direction has negative action when b(R) = 0 is imposed." The argument needs the lapse
  part of the gauge direction to lie in V_a and the multipliers not to outnumber the b's. Four of the eight
  canonical-only truncations have b(R) = 0 and no such direction.
- "That is how the engine's truncation gets the LMS count right." Neither index was counted in the engine. What
  is shown is index arithmetic in tied polynomial truncations: the three in my scan and about forty in the
  referee's, each with a negative bolt direction and the right LMS count.

α = −1 exactly is avoided in the product scans: there G is degenerate on those truncations.

## 5. What this changes

- `FIRST_PRINCIPLES.md`: the sentence "no truncation of this kind has been exhibited" is no longer true. One has
  been, with the cone angle free, and in it the LMS contour and the canonical contour give the same holomorphic
  Gaussian for α in (−1, −1/2), and across the window when the gauge set is not over-resolved. The Verdict there
  is updated to say this and no more.
- It does not make the equivalence a continuum statement. The truncations are finite (n ≤ 16), the truncated LMS
  spectra have complex pairs that the continuum does not show, and for α < −1 the answer depends on how the
  gauge directions are resolved against the fields.
- The phase caution of `FIRST_PRINCIPLES.md` §5 stands: the lemma is for dⁿz, and LMS integrate |dⁿz|.
- Nothing here touches `PROOF.md`, `ADS2.md` or `UNSTABLE.md`.

## 6. Not done

1. The continuum limit of §3, and whether the equality of the Gaussians survives it with the DeWitt
   normalisation.
2. Why the cone-angle direction changes its G-sign at α = −1, and which resolution of the gauge directions is the
   right one for α < −1. Until this is understood, the result for α in (−2, −1) is truncation dependent.
3. The LMS plane where the truncated spectrum has complex pairs. I did not rebuild the referee's planes.
4. Whether a product truncation meeting the condition of §4 exists. It no longer matters for the headline.
5. The counterexample to my first version rests on one referee's numerics and my rebuild, n ≤ 16, M ≤ 72.
6. Other sectors, other dimensions, Λ > 0, beyond one loop, and the starting point: as in `FIRST_PRINCIPLES.md`
   §6.
