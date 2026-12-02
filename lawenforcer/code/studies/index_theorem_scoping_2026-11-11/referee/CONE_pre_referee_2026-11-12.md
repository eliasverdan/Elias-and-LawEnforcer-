# The cone-angle repair: what it fixes and what it exposes

*12 November 2026, after the referee report on `FIRST_PRINCIPLES.md`. Written by the main session; **not
refereed**. Four dimensions, static spherical sector, Λ ≤ 0, one loop. Nothing outside this folder was changed, and
nothing was committed.*

## Verdict

The referee's finding was that the canonical (lapse-imaginary) contour cannot be compared with the LMS contour in
any truncation yet exhibited, because the lapse is tied to g_rr at the bolt. The suggested repair was to untie
them: integrate over the cone angle.

**The repair works for the canonical contour and fails for the comparison.**

1. **It fixes the canonical side, exactly.** With the conical singularity included, the action is linear in the
   lapse with no condition at the bolt. There is then a finite truncation, exactly gauge invariant, in which the
   constraint surface modulo gauge is York's line and nothing else, with York's Hessian to 14 digits. In it the
   canonical contour is admissible if and only if I″ > 0. The referee's "no such truncation has been constructed"
   is answered for this half.
2. **In that truncation the LMS contour is not admissible for α in the upper part of the window.** At α = −0.55 and
   −1.2 the LMS operator has spurious eigenvalues with Re μ ≤ 0 in every case run (0 of 24 right). At α = −1.9 the
   count is right in 24 of 24.
3. **The reason is a counting mismatch, and it has a definite cause.** The g_rr block of the second-order action
   is negative definite. So the canonical contour needs every g_rr direction to be fixed by a lapse multiplier,
   which makes the number of negative directions of the action at least the number of g_rr directions. Near
   α = −1/2 the DeWitt metric has only as many negative directions as there are pure-trace perturbations in the
   truncation, which is fewer. The LMS contour needs the two numbers equal.
4. **In 108 truncations (64 on stable saddles) none makes both contours admissible.** Eight make the canonical one
   admissible; three make the LMS one admissible for all three α tested, and those three are tied truncations of
   the engine's kind, each with the negative direction at the bolt that the referee found. That direction is what
   balances the LMS count there. It is not an accident of collocation.

This is **not a no-go theorem**. §4 gives the conditions a truncation would have to meet; I could not exclude a
tailored one, and did not construct one.

So the statement in `FIRST_PRINCIPLES.md` stands as corrected: the equivalence of the LMS contour with the
canonical cycle is formal. What is new is where the formality sits. It is not at the bolt any more. It is the
difference "(lapse directions) − (negative directions of the DeWitt metric)", which is ∞ − ∞ in the continuum and
does not vanish in the truncations where the canonical contour exists.

| step | status |
|---|---|
| Cone-inclusive action: linear in the lapse, no tie at the bolt | exact (§1); symbolic and numerical checks |
| On tied fields it is the engine's Hessian | checked: ratio 16/P constant to 10⁻¹¹; spectra agree to 6 digits |
| A truncation whose constraint surface modulo gauge is York's line | proved (§2); York's Hessian to 10⁻¹⁴ |
| Canonical contour admissible there iff I″ > 0 | follows; planes built, 24 cases |
| g_rr block of the form is negative definite | exact (§4); checked to 10⁻¹¹ |
| LMS contour admissible in the same truncation | **fails** at α = −0.55 and −1.2; index condition met at α = −1.9 |
| A truncation in which both are admissible for all α in the window | **not found** in 108; not excluded |

`cone_repair.py`: 9 of 9 checks pass. `cone_scan.py`, `cone_scan2.py`: the scans.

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

with 𝒞 the constraint of `FIRST_PRINCIPLES.md` §2 and **no boundary term at the bolt**. The term
−r_h(1 + 3s r_h²) a(r_h) c(r_h) that the referee found in the smooth Hessian is the cone term: on tied fields it is
part of Q̃, and with the cone angle free it is absent.

*Checks C1, C7.* Symbolically the background density vanishes, there is no a² term, and the lapse-linear density
is exactly (1/4) a r² 𝒞. The first-order part of the action vanishes to 2·10⁻¹⁰ (bulk and wall against the bolt
term −π r_h² c(r_h)). On tied fields Q equals the 15 Oct engine's Hessian times P/16, with spread 10⁻¹¹ over
random fields in four geometries, and the DeWitt norms agree to 10⁻¹⁴. The tied truncation of §2 contains the
engine's lowest physical eigenvalue to six digits (2.886267, −0.617297, −5.790579, 1.702851).

## 2. A truncation in which the constraint is imposed exactly

Let q = r f/(r − r_h) = 1 + s(r² + r r_h + r_h²), a positive quadratic. Take

> c = (r − R) p_c,  p_c of degree N−1;   b = p_b/q,  p_b of degree N+2;   a = (r − R) p_a/q,  p_a of degree N+2,

with a(r_h) and b(r_h) independent. Call this space V. The gauge directions with ξ = r(r − r_h)(r − R)η, η of
degree N−2, lie in V; call them W. The form is the continuum Q restricted to V, with the integrals done to
round-off.

**Proposition.** (i) Q is exactly invariant under W. (ii) The truncated constraint, ∫ a 𝒞 r² dr = 0 for every a
in the truncation, holds if and only if 𝒞[b, c] = 0 identically. (iii) The constraint surface modulo W is
one-dimensional, spanned by York's tangent, and Q on it is ½ I″_York (δr_h)² for every lapse.

*Proof.* (i) W consists of true gauge directions and Q is the true form. (ii) r f b = (r − r_h) p_b and
r²f = r(r − r_h) q are polynomials, so 𝒞 r² is a polynomial of degree at most N+2. The multipliers are
(r − R) p/q with p of degree N+2, and (R − r)/q is a positive weight, so the pairing is non-degenerate on
polynomials of degree N+2. (iii) For each c the regular solution of 𝒞 = 0 has (r − r_h) p_b = ∫ from r_h of a
polynomial of degree N+2, so p_b has degree N+2 and the solution is in V. The c in V vanishing at the bolt are
exactly the gauge ones. The value of Q is `FIRST_PRINCIPLES.md` §3. ∎

*Checks C2, C3, C4.* Eight geometries, N = 8, 12, 16. Gauge residual 2·10⁻¹². The kernel of the constraint has
dimension N, one modulo gauge; the constraint holds pointwise to 10⁻¹¹; the action with a random lapse, cone angle
included, equals ½ I″_York (δr_h)² to 10⁻¹³. The inertia of Q on V/W is (N+3 + [I″ > 0], N+3 + [I″ < 0]): N+3
pairs from the multipliers, and York's sign.

**Tied, the same truncation has a second direction.** With a(r_h) = b(r_h) there is one multiplier fewer, and the
constraint surface modulo gauge is two-dimensional. The extra direction has 𝒞 r² proportional to one orthogonal
polynomial of top degree, and its action is negative on every saddle (eigenvalue against the L² norm −12.2, −13.8,
−14.6 at N = 8, 12, 16 for the flat cavity R = 1.2 r_h). This is the referee's direction, now in an exactly
gauge-invariant truncation. Untying removes it.

**So the canonical contour is admissible in V/W if and only if I″ > 0** (*check C6*: the tilted plane of
`FIRST_PRINCIPLES.md` §4, with the corrected Re Q, built explicitly in the algebraic gauge; positive definite in
the 15 stable cases, impossible in the 9 unstable ones).

In the continuum nothing changes: the cone angle is one direction among infinitely many, and boundedness of b at
the bolt is still a property of the function space. What the cone angle supplies is the multiplier that imposes
the constraint at the bolt in a truncation.

## 3. The LMS contour in the same truncation

Take the DeWitt metric G_α on V, the slice G-orthogonal to W, and L = G⁻¹Q on it (*check C5*).

| α | eigenvalues with Re μ ≤ 0 (stable saddle) | negative directions of G / of Q, N = 16 |
|---|---|---|
| −0.55 | 3 | 16 / 19 |
| −1.2 | 1 | 18 / 19 |
| −1.9 | 0 | 19 / 19 |

The physical eigenvalue is there at every α and agrees with the engine. The others are spurious: they are forced by
the index difference, since each real eigenvalue with Re μ ≤ 0 changes neg(Q) − neg(G) by one. At α = −1.9 the
indices match and the count is 0 for I″ > 0 and 1 for I″ < 0 in all 24 cases. I did not build the LMS plane there:
the truncated spectrum has 8 to 10 complex eigenvalues with positive real part, which the continuum operator does
not show.

α = −1 exactly is avoided: there G is degenerate on these truncations (it vanishes on a = b, c = 0).

## 4. Why the counts disagree

Three exact facts.

**(a) Inertia.** In (lapse; y), y = (b, c) modulo gauge, Q = [[0, C], [Cᵀ, Q̃]]. Its negative index is
rank C + (negative index of Q̃ on ker C). The canonical contour is admissible iff Q̃ is positive on ker C.

**(b) The g_rr block is negative definite.**

> Q̃(b, 0) = −(P/8) ∫ (1 + 3s r²) b² dr.

(Two lines from §1: with u = 1/h and ρ = r the action is −(P/4)∫[2N(1 + 3s r²)/u + (4(rN)′ − 2N)u] dr, and only the
first term is non-linear in u. *Check C4b:* 2·10⁻¹¹.) g_rr is the lapse of radial evolution; it enters
algebraically and with the wrong sign, like the conformal factor.

**(c) Near α = −1/2 the DeWitt metric is negative only on pure trace.** G = ‖traceless part‖² + (1 + 2α)‖trace
part‖². For α just below −1/2 its negative index on V is τ, the number of independent φ with (φ, φ, φ) in V. On
the slice it is at most τ.

Consequences, for any truncation V = V_a × V_b × V_c with exact gauge directions W:

- Canonical admissible ⇒ ker C contains no pure-b direction, by (b) ⇒ rank C ≥ dim V_b ⇒ neg(Q) ≥ dim V_b.
- LMS admissible for α near −1/2 ⇒ neg(Q) = neg(G) ≤ τ. And τ ≤ dim{b in V_b : b(R) = 0}, because a pure-trace
  perturbation has b = c and c vanishes at the wall.
- **Both ⇒ every b in the truncation vanishes at the wall, V_b ⊂ V_a ∩ V_c as function spaces, and
  rank C = dim V_b.**

The natural truncations do not meet this. g_rr at the wall is not boundary data, and the gauge directions move it
(δb(R) = 2ξ′(R)). If b(R) = 0 is imposed, the gauge parameters need ξ′(R) = 0, which leaves a second non-gauge
c-direction; its kernel element is a true gauge direction corrected by a pure-b piece, so by (b) its action is
negative. `cone_scan2.py` shows it: −3.57 in the flat stable cavity, equal degrees, cone angle free.

*The scans.* 108 truncations: polynomial degrees varied around equal and around §2's, with b free or zero at the
wall, cone angle free or tied, five geometries. On the 64 with I″ > 0:

| | number |
|---|---|
| canonical admissible, LMS admissible at all three α | 0 |
| canonical admissible, LMS admissible at α = −0.55 | 0 |
| canonical admissible only | 8 |
| LMS admissible at all three α only | 3 |
| neither | 53 |

The three LMS-good ones are tied with equal degrees, flat space. Each has constraint-surface eigenvalues like
(−14.2, 0.006, 4.04): the negative bolt direction, the nearly null one, and York's. There the multipliers number
one fewer than the trace directions, and the negative bolt direction makes up the difference in neg(Q). That is
how the engine's truncation gets the LMS count right, and why the canonical contour cannot live in it.

**What is not shown.** That no truncation meets the boxed condition. The condition asks V_b and V_c to be the same
function space, closed under the gauge map up to one dimension, and to contain York's tangent in the gauge
b(R) = 0. Spaces generated by repeatedly applying ξ ↦ r ξ′ − r f′ξ/(2f) to one function have the closure
property, so a tailored truncation may exist. I did not construct one, and even then the index equality is
necessary for the LMS contour, not sufficient.

## 5. What this changes

- `FIRST_PRINCIPLES.md` §4, "where this is only formal": the bolt obstruction to the *canonical* contour is
  removed by the cone angle, in a truncation that is exact. That paragraph should now say so.
- The comparison with LMS remains formal, for a different reason: §4 here. The mismatch is the finite shadow of
  the ∞ − ∞ in `FIRST_PRINCIPLES.md` §5.
- For α well below −1 the mismatch closes in the truncation of §2 (α = −1.9: indices equal, count right). I have
  not located the threshold, and with complex pairs in the truncated spectrum I do not claim the LMS plane there.
- Nothing here touches `PROOF.md`, `ADS2.md` or `UNSTABLE.md`. Those are statements about the continuum operator
  on smooth fields; the engine's lowest eigenvalues are reproduced.

## 6. Not done

1. Not refereed. The Proposition of §2 and facts (a)–(c) are short, but the chain of consequences in §4 should be
   re-derived by someone else, in particular τ ≤ dim{b : b(R) = 0} and the claim about the second c-direction.
2. No truncation beyond polynomial ones, N ≤ 16 in the checks and N = 10 in the scans. No tailored truncation.
3. The LMS plane was not built anywhere in V; only the index condition and the count were checked.
4. Where between α = −1.2 and −1.9 the truncation of §2 starts to work, and whether that value means anything.
5. Other sectors, other dimensions, Λ > 0, beyond one loop: as in `FIRST_PRINCIPLES.md` §6.
