# The canonical contour at one loop, and how far a derivation goes

*12 November 2026. Written by the main session. **Refereed the same day** (`referee/REFEREE_UNSTABLE_FP_2026-11-12.txt`): one MUST
finding (the Verdict claimed an equivalence that is only formal) and ten SHOULD, applied below
(`referee/DISPOSITIONS_UNSTABLE_FP_2026-11-12.txt`). The text before the referee is kept as
`referee/FIRST_PRINCIPLES_pre_referee_2026-11-12.md`. Four dimensions, static spherical sector, Λ ≤ 0,
one loop. Revised the same day after the referee report on `DET.md` and `DERIVATION.md`, whose criticisms of the
word "derived" apply here too and are taken on board in the Verdict. Nothing outside this folder was changed, and
nothing was committed.*

## Verdict

**A covariant cycle that reproduces the reduced Gaussian is constructed formally for the static spherical sector
at one loop: metric real, lapse imaginary, fields smooth at the bolt. In any finite truncation in which the
constraint surface modulo gauge carries York's Hessian and nothing else, the LMS contour, when it converges, lies
in the same connected family and gives the same holomorphic integral. In the nodal truncation the comparison fails
at the bolt (§4, §6 item 1). `CONE.md` (later on 12 Nov, refereed) exhibits truncations of the required kind by
freeing the cone angle: in them both contours are admissible iff I″ > 0, for α in (−1, −1/2) in every case tried,
and for α < −1 unless the gauge directions are over-resolved. The continuum limit is not taken. The LMS rotation
itself is not singled out, the
cycle is not shown to be unique, and the starting point is not independent first principles.** The chain is:

> reduced Hamiltonian theory  ⇒  integral over the constraint surface  ⇒  covariant integral with the lapse on the
> imaginary axis  ⇒  (Cauchy)  any admissible contour, the LMS one included.

Each arrow is formal. The first is a quoted, calibrated, flat-space result (§1); the second uses a delta
functional, an unevaluated Jacobian and a regularity condition at the bolt imposed by hand (§4); the third is a
finite-dimensional lemma (§5). Two things come out:

1. **At one loop the value is not a choice; the cycle is.** For a non-degenerate quadratic action the Gaussian
   integral is the same on every convergent real contour, and a convergent contour always exists. So the question
   is not whether some contour converges but which cycle the physical integral defines. The reduced theory
   answers, formally: metric real, lapse imaginary. On that cycle the integral converges iff I″ > 0.
2. **In a truncation of the kind just described, the LMS contour is a member of the same connected family when
   it converges.** It then gives the same holomorphic integral; the LMS prescription itself integrates |dⁿz|,
   which differs by a phase i^k with k infinite (§5). By `PROOF.md` and `ADS2.md` it converges whenever the
   canonical cycle does (I″ > 0), and by `UNSTABLE.md` (refereed 12 Nov) it fails, by exactly one eigenvalue, when
   I″ < 0. Any other rule that converges on the same saddles
   would do as well: nothing here prefers the LMS rotation.

It is **not** a first-principles derivation of the conformal rotation. Six things stand in the way (§6): the
starting point is itself calibrated on the Euclidean answer; the infinite-dimensional version of the Cauchy step;
the phase of the infinitely many rotated directions; the endpoint factors of the determinant; everything beyond
one loop; and every mode outside this sector.

| step | status |
|---|---|
| 1. Starting point: Z = ∫ dm μ(m) e^(−I_York(m)), from the reduced Hamiltonian theory | from the literature (Louko–Whiting; reading partly confirmed by the earlier referee, who read their pp. 13–23 and did not check "constraints solved classically" against their §§III–IV). Flat space only, and calibrated: see §1 |
| 2. The Hessian is linear in the lapse | exact; engine: lapse block zero to 3·10⁻²² |
| 3. The constraint surface modulo gauge is one-dimensional | proved (one first-order equation, §3) |
| 4. On it the Hessian is I″_York, for any lapse and any gauge | from York's reduction (three assumptions, §3); engine: 1.8·10⁻¹² in 40 random cases; referee: 2.9·10⁻¹⁰ in 36 |
| 5. Lapse imaginary ⇒ the reduced Gaussian | formal; fails in the nodal truncation (§4) |
| 6. All admissible contours give the same Gaussian integral | proved in finite dimensions; checked on 160 random forms |
| 7. The LMS contour is admissible when I″ > 0 | `PROOF.md`, `ADS2.md` (refereed). "Only when": `UNSTABLE.md` (refereed 12 Nov) |
| 8. Step 6 in infinite dimensions; the phase; the endpoint factors | **not proved**. The referee's corrected form of `DET.md` gives det L/det G = c(λ) I″ f(R)^(3/4)/√(r_h(1+3s r_h²)/2), by leading WKB checked to 0.3 % |

`canonical_checks.py`: 5 of 5 checks pass.

## 1. The starting point

Louko and Whiting quantise spherically symmetric gravity in a box after solving the constraints classically. One
canonical pair survives, the mass and its conjugate, and the trace of the continued evolution operator is a real
integral over the mass with exponent minus York's reduced action,

> I_York(m) = β_wall E(m) − A(m)/4.

Nothing here has a wrong sign. A saddle of I_York contributes a Gaussian factor iff I″ > 0. If I″ < 0 the saddle
is a minimum of the integrand on the real line and is not a peak of the integral.

I take this as the starting point. It is a trace over a physical Hilbert space, but it is not an independent
benchmark, as the referee of `DERIVATION.md` points out from the paper itself:

- the evolution parameters are set to the values that reproduce the semiclassical Euclidean estimate
  (T_B = −iβ, and the horizon boost parameter −2πi "by the same logic"; their pp. 15–16);
- the trace diverges and is renormalised;
- the weight in m is a choice, constrained only to vary slowly;
- it is flat space. For AdS the known reduced treatment (Louko–Winters-Hilt, gr-qc/9602003) has asymptotic
  boundary conditions, not a box. So for s > 0 the starting point of this note is an assumption by analogy.

What §§2–5 show is therefore conditional: *if* the physical integral is the real integral over the constraint
surface, *then* its covariant form is the lapse-imaginary cycle, and LMS agrees with it where LMS converges.

## 2. The lapse enters linearly

Write a static spherical perturbation as h = (a, b, c): relative perturbations of g_ττ, g_rr and the sphere. The
Einstein–Hilbert action with the Gibbons–Hawking–York term is linear in the lapse, so the second-order action has
the form

> Q(a, b, c) = ∫ a · 𝒞[b, c] w dr + Q̃(b, c),

with no term quadratic in a, and weight w ∝ r². 𝒞 is the linearised Hamiltonian constraint, δG^τ_τ,

> 𝒞[b, c] = −(r f b)′/r² + c/r² + f c″ + (3f/r + f′/2) c′.

The display hides a boundary term at the bolt, found by the referee. In the engine's units the part of the
Hessian linear in a is exactly

> 4 ∫ a 𝒞[b, c] r² dr − r_h(1 + 3s r_h²) a(r_h) c(r_h).

The second term is counted inside Q̃ only through the tie a(r_h) = b(r_h) of §3. It is the term through which the
cone angle couples to the horizon area. It does not affect §4, where α vanishes at the bolt, but it is where the
obstacle of §4 and §6 item 1 sits.

*Check K1.* In the engine the lapse–lapse block vanishes to 2.9·10⁻²² on 25 pairs of smooth lapse perturbations in
each of 10 geometries.

## 3. The constraint surface

Smooth perturbations have a = c = 0 at the wall (Dirichlet data) and a = b at the bolt (no conical defect). Gauge
transformations are radial vector fields vanishing at both ends; they shift c by 2ξ/r. The other static spherical
components (h_τr and the vector field along ∂_τ) are pure gauge and decouple by τ-reflection, so they do not change
the count below.

𝒞[b, c] = 0 is a first-order equation for b once c is given:

> r f b = ∫ from r_h to r of [ c + r²f c″ + (3rf + r²f′/2) c′ ] dr,

with no integration constant, because b must be finite at the bolt where f = 0. So a solution is fixed by c. Any c
vanishing at both ends is pure gauge. Hence **the constraint surface modulo gauge is one-dimensional**, labelled by
c(r_h), the variation of the horizon area. The lapse perturbation a is left completely free, apart from its two
end values.

On this surface the action is York's, because York's reduced action is the action evaluated on smooth
solutions of the Hamiltonian constraint with the wall data fixed. This is an appeal to York's reduction, verified
numerically, not a separate derivation. It uses three things: every smooth solution of the linearised constraint
is tangent to a curve of smooth solutions of the full constraint (true here, the constraint being a first-order
equation for g_rr solved by quadrature); the first-order term drops because I′_York = 0 at the saddle; and York's
formula needs a smooth bolt at fixed period, which is the tie a(r_h) = b(r_h). At second order:

> Q = ½ I″_York · (δr_h)²,   δr_h = r_h c(r_h)/2,   for every lapse a and every representative c.

*Checks K2, K3, K5.* Forty random pairs (c, a), ten geometries, stable and unstable: the engine Hessian equals
32π I″_York (δr_h)²/P to 1.8·10⁻¹² (P is the coordinate period; the factor is the engine's units), and its pairing
with any further lapse perturbation vanishes to 10⁻¹⁸. Nine different lapse profiles and diffeomorphisms for the
mass variation give the same number to 10⁻¹².

## 4. The canonical contour

Take the contour

> Γ_can:  a = ā[b] + iα,   b and c real,

where α is real and vanishes at both ends, and ā[b] is any fixed real extension of the end values of a. Because Q
is linear in a,

> ∫ Dα exp(−i ∫ α 𝒞 w dr) = δ[𝒞],

and on the support of the delta function the remaining a-dependence drops out. So

> ∫ over Γ_can of exp(−Q) = J · ∫ d(δr_h) exp(−½ I″_York (δr_h)²),

where J is the Jacobian of the map b ↦ 𝒞[b, c] and of the gauge fixing. It is formally ultralocal in an algebraic
gauge on c; that is not established, and it is not true of the LMS slice, whose determinant carries endpoint
factors (table row 8).

This is the reduced integral of §1 at one loop. **Formally, imaginary lapse with real metric is the covariant
form of having solved the constraint.** It converges iff I″ > 0.

**Where this is only formal.** The multiplier α vanishes at the bolt, because a is tied to b there. So the delta
functional imposes 𝒞 = 0 on the open interval only. A first-order equation for b needs one more condition,
regularity at the bolt, and that is supplied by the choice of function space (§3), not by the lapse integral. In
the engine's nodal truncation the referee finds the consequence: the truncated constraint surface modulo gauge is
three-dimensional. One direction is York's tangent, with York's Hessian to 10⁻¹⁰. One is a zero-norm spike at the
bolt node (the cone-angle direction), null in the limit. One grows like 1/(r − r_h) toward the bolt, consistent
with the solution b = K/(r f) that §3 removes by hand, and its action is negative and proportional to N² on every
saddle, stable or not. So in that truncation the evaluation above gives a Gaussian with a divergent negative
direction, and the tilted plane below is admissible for no (t, t′). Any regularisation has to put the regularity
condition in by hand or untie the pair at the bolt (integrate over the cone angle, as the Lorentzian derivations
of Marolf 2203.07421 do before the area integral). Neither is done here.

**Later on 12 Nov, `CONE.md` (refereed):** the cone-angle repair was tried, and it works in finite truncations.
With the cone angle free there are exactly gauge-invariant truncations whose constraint surface modulo gauge is
York's line, with York's Hessian, and the canonical contour is admissible in them iff I″ > 0. In one family (found
by the referee of `CONE.md`, rebuilt by me) the LMS contour is admissible in the same truncation, also iff I″ > 0.
In product truncations it is not, near α = −1/2; my first version of `CONE.md` took that for the general case and
was wrong. For α < −1 the LMS count is off by one when the gauge directions are resolved much more finely than
the fields; that is not understood. The continuum limit is not taken.

Γ_can itself is only conditionally convergent (the α-integral is a Fourier integral), but it is a limit of
admissible contours. Tilt it to a = iα + t𝒞[y], y = y_r − it′𝒞†α, where y_r is the real (b, c). Then
Re Q = t‖𝒞y_r‖² + Q̃(y_r) + t′‖𝒞†α‖² − t′² Q̃(𝒞†α) − t t′² ‖𝒞𝒞†α‖². (The last term was missing before the
referee.) In a finite truncation this is positive definite for t large and t′ small compared with 1/t, provided
Q̃ is positive on the kernel of 𝒞 modulo gauge and a gauge is fixed (Q̃ vanishes on the gauge directions inside
the kernel). In the smooth continuum that proviso is I″ > 0; in the nodal truncation it fails, as just described.
Where it holds, the integral does not depend on t and t′ (§5), and the delta-function evaluation is its limit.
The tilted a satisfies a(r_h) = b(r_h) only after a real extension is added back.

The conformal factor is not rotated on Γ_can. The lapse is. In the gauge-invariant language of the earlier notes
the negative directions of Q on the physical space are one per radial point, and so are the lapse directions.

## 5. Every admissible contour gives the same integral

**Lemma.** Let Q be a non-degenerate complex symmetric form on ℂⁿ. Call a real n-plane Γ admissible if Re Q is
positive definite on it. Then the admissible planes form a connected set, and ∫_Γ exp(−Q) dⁿz takes the same value
on all of them, up to the orientation of Γ.

*Proof.* Re Q is a real form of signature (n, n) on ℝ²ⁿ, since Re Q(iv) = −Re Q(v). Admissible planes are its
maximal positive subspaces. These are the graphs of strict contractions from one maximal positive subspace to its
orthogonal complement, a convex set. For a frame B of Γ the integral is π^(n/2) det B / √det(BᵀQB), where BᵀQB has
positive definite real part and so a continuous square root of its determinant. Its square is πⁿ/det Q, a constant.
A continuous function with constant square on a connected set is constant. (An admissible plane is automatically
totally real, and the family is contractible, so the orientation can be chosen continuously.) ∎

*Check K4.* 160 random complex symmetric forms, n = 2 to 8, six admissible planes each: largest relative
difference 3.5·10⁻⁹.

So in a finite truncation in which the tilted canonical contour is admissible: if the LMS contour is admissible
too, its integral of the holomorphic volume form equals the one over the tilted canonical contour, hence the
reduced integral. The nodal truncation is not of this kind (§4). `CONE.md` §3 exhibits truncations that are, with
the cone angle free.

A caution on phases. The lemma is for the holomorphic form dⁿz, whose restriction to a contour with k rotated
directions carries a Jacobian i^k. LMS and Gibbons–Hawking–Perry integrate |dⁿz|, which drops it; that is what
makes their answer the positive number ∏ μ_i^(−1/2) on a stable saddle. Here k is infinite, so the phase is
regularisation dependent (Polchinski's phase of the sphere is the standard example).

The normalisation ∫ exp(−G) of the DeWitt measure is a second Gaussian with its own admissible family. LMS use one
contour for both. The canonical contour is admissible for Q but not for G, so it must be normalised on a different
plane. The ratio is det(G⁻¹Q)^(−1/2) either way. Its phase is i to the power (lapse directions) − (negative
directions of G), plus one factor of i if I″ < 0. The first difference is ∞ − ∞ and vanishes only if the two are
matched point by point, which fails by one unit at the bolt in a nodal truncation (§6 item 1). With that
matching it is the α-independent index of `NOTE.md`; an unstable saddle then gets the factor i of
Gross, Perry and Yaffe.

**What the LMS rule adds, and what it does not.** It does not select the value: that is fixed. A contour never
fails to exist; only a rule can fail to supply one. The LMS rule supplies a contour on which the action and the
measure normalisation converge together, and a test (all eigenvalues in the right half-plane) for when its
particular contour does. `PROOF.md` and `ADS2.md` show that the test passes whenever I″ > 0 in this sector for
Λ ≤ 0. The trivial rule "diagonalise and rotate if I″ > 0, otherwise stop" would pass the same comparison, so this
is agreement with the canonical cycle, not a derivation of the rule.

## 6. Where it stops

1. **Infinite dimensions.** The lemma is finite-dimensional. In the continuum the statement needs a regularisation
   in which the two contours can be compared, and the equality of the regularised determinants with their local
   factors. `DET.md` claims the determinant ratio is I″_York times a local factor; that note is with the referee,
   and its own list says the local factors were not computed.

   The obvious regularisation fails, as §4 describes. In a nodal truncation the lapse has one free value fewer
   than there are conformal directions, because smoothness ties it to g_rr at the bolt. The truncated constraint
   surface then has two extra directions (the 11 Nov rotation-derivation study: three instead of one, index off by
   one, in nine saddles out of nine). The referee located them: both are at the bolt, none at the wall. One is
   null in the limit. The other is not a bounded negative mode: its action goes to −∞ like N² (Q/K² = −6.4·10³,
   −2.6·10⁴, −1.06·10⁵ at N = 24, 48, 96 for the flat cavity R = 1.2 r_h). In the continuum b = K/(r f) has action
   −∞, so it cannot be dismissed as suppressed; it has to be excluded by the definition of the space. Rotating
   the tied pair at the bolt, or integrating over the cone angle, are proposals; neither has been tested.
2. **The measure.** The reduced theory leaves its measure in m free. The covariant side predicts one (the factor J
   and the DeWitt normalisation). Whether that prediction is the "right" measure cannot be tested at this order.
3. **One loop only.** Beyond the Gaussian, admissible contours are no longer all equivalent, and Horowitz, Marolf
   and Santos argue that the full action is unbounded below even on the constraint surface. Nothing here addresses
   that. This is the conformal-factor problem proper, and it remains open.
4. **This sector only.** The reduced theory exists for spherical symmetry. For the time-dependent spherical modes
   the same construction should work with momenta present; for non-spherical modes there are physical gravitons
   and the starting point would have to be their reduced phase space. The lapse-linearity used in §2 holds for all
   perturbations of a static background, so §4 has an analogue, but §3 does not: I have not examined it.
5. **The starting point.** §1 is quoted, calibrated and flat-space only (see §1). What a derivation would need
   is the route the referee names: start from the Lorentzian phase-space integral whose trace is Louko–Whiting's,
   keep the lapse and shift integrals instead of solving the constraints classically, and show the resulting
   cycle is this one. §§2–4 do the Lagrangian half of that for static modes, from the reduced side. The phase-space
   half, with momenta and their indefinite kinetic term, is not attempted.
6. **Λ > 0.** For de Sitter cavities the LMS contour's convergence domain is not the thermodynamic one (15 Oct
   notes), so step 7 fails there even if steps 1–6 go through.
7. **Diagonalisability** of the LMS operator, as in `PROOF.md` §8.

## 7. Prior art, as far as I know it

- Imaginary lapse to impose the constraints: standard (Halliwell–Hartle). Schleich, Phys. Rev. D 36, 2342 (1987),
  and Hartle–Schleich derive the conformal rotation from the reduced phase-space integral for linearised gravity
  on flat space: the direct ancestor of this note. Marolf, arXiv:2203.07421, poses the same question for
  black-hole saddles from the Lorentzian side. None of these was re-read for this note.
- The action on the constraint surface is York's reduced action: Whiting–York, Louko–Whiting. Not new.
- Equivalence of convergent Gaussian contours: standard in the Picard–Lefschetz literature. Not new.
- What may be new: assembling these for the black-hole cavity at second order with the bolt handled explicitly
  (§3), and the comparison of the LMS contour with the canonical cycle, which is formal (§4), with the convergence
  domains proved equal in this sector for Λ ≤ 0 in four dimensions (`PROOF.md`, `ADS2.md`, `UNSTABLE.md`). I have
  not searched for this specifically, and Marolf–Santos 2202.11786, where the rule first
  appears, is still unread.
