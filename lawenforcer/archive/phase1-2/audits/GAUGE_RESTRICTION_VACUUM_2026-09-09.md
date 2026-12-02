# Gauge restrictions: an admissible broken vacuum, but no unavoidable selection

9 September 2026. Completed successor to the [homogeneous-gauge vacuum obstruction](PROTECTED_PARENT_VACUUM_2026-09-09.md). The previous action, registrations, implementations and results are preserved. No numbered gate is opened.

**Answer.** A common representation trace reduces the four gauge densities to two and admits stable electroweak-broken angular vacua when their edge contrast is sufficiently large. It does not determine that contrast. More decisively, no nonempty restriction acting only on the four positive minimal gauge densities can make electroweak breaking unavoidable while the present fermion coefficients remain free. An allowed matched-fermion choice always retains a strict symmetric global minimum, for every admitted gauge-density tuple.

The concrete equal-integrated-strength proposal fixes the contrast to 4 for the existing lengths. It produced no interior local minimum in the 206 tested fermion cases. We do not have an all-coefficient exclusion for that proposal; we do have an exact exclusion of its midpoint vacuum. A large-contrast example from the unchanged fermion grid supplies a positive vacuum witness, and a separate analytic existence proof establishes an open region of successful inputs.

## 1. What a physical gauge restriction actually fixes

In the inherited invariant forms, write the four positive coefficients as rho_s4, rho_s5, rho_l4 and rho_l5. Local H=(SU(4) x Spin(5))/diag Z2 symmetry permits all four independently. Its two nonisomorphic simple factors cannot be exchanged by a symmetry of H.

The existing internal representation R=(4,4) has

\[
 \operatorname{Tr}_R F^2=2\,[b_4(F_4,F_4)+b_5(F_5,F_5)],
 \qquad b_4=2\operatorname{tr}_4,\quad b_5=-\operatorname{tr}_5.
\]

Declaring one unweighted representation trace on each edge therefore imposes

\[
 (\rho_{s4},\rho_{s5};\rho_{l4},\rho_{l5})
       =\rho\,(r,r;1,1),\qquad \rho,r>0.
\]

This reduces four gauge action coefficients to two. The common scale rho cancels from the angular determinant, leaving one angular input r. A trace action is a recognizable geometric principle, but it is an additional action restriction: H invariance alone does not forbid unequal ideal weights. Spectral-action constructions illustrate how such matching relations can follow from an imposed action principle; they do not establish this graph's complete action or quantum protection. [Chamseddine and Connes, The Spectral Action Principle](https://arxiv.org/abs/hep-th/9606001).

At aligned tree matching, with no localized gauge terms, this restriction already gives

\[
 Z=\rho(rL_s+L_l),\qquad
 g_C^{-2}=g_W^{-2}=Z,\qquad g_Y^{-2}=\frac53 Z,
 \qquad \sin^2\theta_W=\frac38.
\]

This familiar matching relation follows before vacuum selection and requires a declared matching scale and subsequent threshold/running treatment. It is not a new relation derived from the selected vacuum or an observed weak-angle fit.

| Proposed restriction | Remaining positive gauge coefficients | Physical and vacuum status |
|---|---:|---|
| Same local density across the seam for each ideal | 2 | Natural for a gauge operator with uniform local coefficients; the stronger theorem below excludes an interior ground state. |
| One R trace on each edge | 2 | Fixes ideal ratios; leaves the actual edge contrast r free. Broken vacua are admitted at large contrast. |
| One R trace with the same local coefficient everywhere | 1 | Fully homogeneous; inside the obstruction. |
| One R trace plus equal integrated edge strengths | 1 at fixed lengths | Fixes r=L_l/L_s=4; an additional matching postulate, with no success in the tested cases. |

Ordinary proper-length integration does not turn a uniform local density into an inverse-length density. The unequal far reductions and unequal lengths provide no edge-exchange symmetry forcing equal integrated strengths. An actual simple gauge parent can motivate a trace relation, but it changes the field inventory: for example, Spin(11) adds 30 gauge generators beyond H, and its ordinary complex spinor contains both (4,4) and (bar4,4). Its new determinants cannot be omitted while claiming its symmetry as a complete justification.

The [restriction audit](GAUGE_RESTRICTION_VACUUM_2026-09-09_RESTRICTIONS.md) gives the coefficient counts, parent embeddings, induced-action qualifications and allowed counterterms. Boundary gauge matching remains an independent issue in higher-dimensional effective theories; a known tower by itself does not fix the boundary couplings. [Contino et al., Running and Matching from Five to Four Dimensions](https://arxiv.org/abs/hep-ph/0108102).

## 2. The exact way contrast weakens the gauge barrier

Keep the actual hard weld, the weighted hypercharge projection, and the complete gauge/normal/ghost multiplicity. Set T=L_s+L_l, x=sin^2(theta/2), and

\[
 \chi=\frac{4r}{(1+r)^2}.
\]

The charged factor simplifies to

\[
 F_W(p;r)=\frac{\chi}
 {2\{\sinh^2(pT)-(1-\chi)\sinh^2[p(L_l-L_s)]\}}.
\]

For the common-trace restriction F_Z=(8/5)F_W. Thus r and 1/r give exactly the same angular potential. The density jump suppresses the gauge contribution; an overall rescaling rho does not. At either extreme r tending to zero or infinity, the gauge energy and its first angular derivative converge uniformly to zero. The existence arguments use sufficiently extreme finite positive coefficients, not a singular zero-density operator.

The [gauge analysis](GAUGE_RESTRICTION_VACUUM_2026-09-09_GAUGE.md) also strengthens the negative theorem: equal Spin(5) density on the two edges is enough to exclude every interior global minimum, even when the two SU(4) densities are arbitrary and unequal. The endpoint-chord margin is bounded below by

\[
 \frac{x(1-x)}{\pi^2T^4}
 \left[\frac{85653}{8192}\zeta(5)-9\zeta(3)\right]>0.
\]

The sign has an exact rational proof. The result retains all positive fermion kinetic coefficients, every finite common bridge and arbitrary real constant parent-symmetric bulk masses. Finite contrast neighborhoods are also excluded by explicit sufficient inequalities. Those inequalities are not claimed to locate the exact boundary of successful models.

For common trace and equal integrated strengths, r=4, the gauge factor is between 64% and approximately 73.5% of the homogeneous value. This lies outside the proved all-angle obstruction. Nevertheless the midpoint obeys the exact bound

\[
 V(1/2)-\frac{V(0)+V(1)}2
 \ge\frac{24831\zeta(5)}{409600\pi^2T^4}>0.
\]

Hence theta=pi/2 cannot be its ground state for any admitted fermion coefficients. Interior angles closer to an endpoint remain unresolved in the unrestricted continuous coefficient space.

## 3. A concrete broken-vacuum witness

The [registered experiment](GAUGE_RESTRICTION_VACUUM_2026-09-09_REGISTRATION.md) reused all 206 preceding fermion cases, with L_s=.25 L0, L_l=L0, zero bulk masses, and three families. Each was evaluated at r in {1/256,1/64,1/16,1/4,1,4,16,64,256}: 1854 cases. No primitive angular selector, new physical field or observed input was added.

| Density contrasts | Cases at each contrast | Interior lowest points detected | Interior local minima detected |
|---|---:|---:|---:|
| 1/256 and 256 | 206 | 1 | 2 |
| 1/64, 1/16, 1/4, 1, 4, 16 and 64 | 206 | 0 | 0 |

The two successful reciprocal realizations represent one angular potential, not two independent mechanisms. Their unchanged fermion inputs are eta=.1 L0 at both junction sources, a=1 L0 at both short-far supports, b=.3 L0 at all six long-far supports, and lambda=1. At r=256 the resolved stationary point is

\[
 \theta_*\simeq0.3872887335,\qquad
 V(\theta_*)-V(0)\simeq-8.45211446\times10^{-6}L_0^{-4},
\]
\[
 V''(\theta_*)\simeq3.45068943\times10^{-4}L_0^{-4}>0.
\]

The opposite endpoint is higher than alignment by 7.48655826 x 10^-4 L0^-4. Both endpoint angular curvatures are negative. The stationary point has positive radial angular curvature and is below both symmetric endpoints. Its numerical signs are much larger than the measured integration discrepancies. The finite search does not certify that every possible stationary point was found; it supplies a resolved stable interior minimum and evidence that the ground state is interior.

The actual Wilson norm is f^2=2/[L_s/rho_s5+L_l/rho_l5]. At rho_l5=1/L0 and r=256 it is approximately 1.99804878/L0^2, giving a static curvature mass squared approximately 1.72702962 x 10^-4/L0^2. This is not a loop-corrected particle pole. The reciprocal contrast gives the same potential but a different Wilson norm when the same long-edge density is held fixed. The overall gauge scale remains an input controlling physical normalization and perturbative matching.

## 4. Why the escape exists, and why its angle is not fixed

For each fermion pair the determinant is affine in x. Its negative logarithm is strictly convex. On the independent slice eta=a=.1 L0, lambda=1, the endpoint energy difference changes sign as the common long-far kinetic length b increases. Exact integral inequalities prove a finite equal-energy value exists between .1 L0 and 1000 L0, without numerical scanning. At that value the fermion energy is strictly below its endpoint chord at every interior point and has a unique stable interior minimum. Uniform suppression of the gauge contribution then preserves a unique interior global minimum for sufficiently large finite contrast and an open neighborhood of inputs. See the [analytic existence proof](GAUGE_RESTRICTION_VACUUM_2026-09-09_FERMIONS.md).

The separately registered numerical equality is b*=.8236754592 L0. It is explicitly a diagnostic parameter choice, not a derived physical coefficient. At r=1/256:

| b/b* | Selected numerical angle | Energy below the lower endpoint, in L0^-4 |
|---:|---:|---:|
| .99 | 2.038193560 | 3.06147 x 10^-5 |
| 1 | 1.287203107 | 4.94210 x 10^-4 |
| 1.01 | .914182105 | 2.20493 x 10^-4 |

All three have positive radial curvature. Thus success is not confined to exact endpoint equality, but the remaining allowed fermion freedom strongly changes the angle.

On the balanced slice, increasing r above one makes endpoint 0 lose local stability at approximately 80.71672592 and endpoint pi at approximately 165.0365770. These are local-stability thresholds. The original bracket for the change in the detected ground state remains [64,256], with its reciprocal. We have not identified either local threshold as an exact global coexistence boundary.

## 5. A general obstruction to a gauge-only solution

Take any nonempty proposed restriction on the four positive minimal gauge densities. Select any finite positive density tuple that it admits. The remaining allowed fermion action includes the matched-far-product class, for example all far kinetic lengths equal and positive, with a finite nonzero common bridge.

For that class every fermion factor has B-A>=0 at all momenta, with strict inequality almost everywhere. Consequently

\[
 V_F(x)>V_F(1)\quad (x<1).
\]

Every positive minimal gauge-density tuple also has V_G(x)>=0 and V_G(1)=0. Therefore

\[
 V_F(x)+V_G(x)>V_F(1)+V_G(1)\quad (x<1).
\]

The symmetric pi endpoint is the strict global minimum. This counterexample uses neither a zero bridge nor a singular boundary coefficient, and it survives arbitrary constant parent-symmetric scalar bulk masses.

**No restriction on these gauge densities alone can make the broken vacuum unavoidable while the present fermion freedom is retained.** This is a structural result over the continuous coefficient class, independent of the numerical grid. It does not prohibit a restriction tying gauge and fermion data together, localized gauge operators, changed field content, or a different domain.

## 6. Verification and programme consequence

The [implementation](GAUGE_RESTRICTION_VACUUM_2026-09-09_MODEL.py), [checker](GAUGE_RESTRICTION_VACUUM_2026-09-09_CHECKS.py) and [preserved result](GAUGE_RESTRICTION_VACUUM_2026-09-09_RESULT.json) record all cases and input hashes. All 42 original controls pass. The [separate validation registration](GAUGE_RESTRICTION_VACUUM_2026-09-09_VALIDATION_REGISTRATION.md), [validation source](GAUGE_RESTRICTION_VACUUM_2026-09-09_VALIDATION.py) and [validation result](GAUGE_RESTRICTION_VACUUM_2026-09-09_VALIDATION.json) close the original checker's omission of adaptive comparisons for the grid witnesses and add exact algebra and normalization controls; all 22 pass.

The full 58-dimensional weighted endpoint matrix agrees with the reduced determinant within 2.4 x 10^-12. All 1854 order-64/order-128 comparisons agree in classification, with maximum recorded numerical difference below 2.7 x 10^-15. Independent adaptive comparisons differ by less than 5.9 x 10^-14 across both witness sets. The earlier analytic omitted energy-tail bounds apply because the common-trace gauge factor only decreases and the fermion action is unchanged. These are consistency checks and analytic tails, not directed floating-point enclosures.

The [independent review](GAUGE_RESTRICTION_VACUUM_2026-09-09_REVIEW.md) checks the restrictions, new matrix implementation and proofs. All vacuum conclusions concern the specified leading real one-loop angular energy on a fixed background. No complete scalar/PQ/radion/gravity vacuum, realistic flavour spectrum, quantum pole or radiatively protected ultraviolet matching construction has been supplied.

The next substantive restriction must connect sectors: it must exclude the matched-fermion counterexample while determining enough of the gauge contrast and fermion response to constrain the vacuum and an observable. A common microscopic origin of the gauge metric and fermion boundary operators is a concrete class of candidates to construct and test. Merely choosing a successful large contrast, or adding a potential that targets it, does not achieve that objective.
