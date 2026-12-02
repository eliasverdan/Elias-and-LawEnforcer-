# Common origin for gauge and fermion operators: exact constructions and a new obstruction

9 September 2026. Completed response to the [gauge-only limitation](GAUGE_RESTRICTION_VACUUM_2026-09-09.md). Historical actions, Cards, registrations and results are preserved; no numbered gate is opened.

**Result.** We constructed two explicit local mechanisms that relate gauge and fermion operators. Neither supplies the desired unavoidable electroweak-broken ground state. The resolved geometric parent produces exact relations and removes independent seam coefficients, but an analytic theorem shows that its whole transparent, parent-scalar class selects the electroweak-symmetric pi endpoint. A heavy junction mediator gives a genuine matching identity, but leaves the bulk gauge densities and far-boundary freedom independent and retains the symmetric-vacuum counterexample.

The geometric result is stronger than a failed scan. It holds for arbitrary regular positive common gauge profiles, smooth conformal geometry and arbitrary real scalar mass profiles, with the stated endpoint domain. A successful common origin must generate an internal or chiral boundary response beyond this class, and must determine the parameters of that response.

## 1. First construction: resolve the boundary operators into actual geometry

The [local parent construction](COMMON_ORIGIN_WILSON_2026-09-09_CONSTRUCTION.md) places the existing H gauge fields and three R=(4,4) Dirac families on one connected interval. The same minimally coupled action is used throughout finite collars and a central connector. The original subgroup reductions and mixed fermion polarizations remain only at the physical far endpoints.

For a conformally flat five-dimensional metric with factor a(z)>0, the common-trace gauge density is rho(z)=a(z)/g5^2. Canonical normalization chi=a^2 Psi converts the Dirac operator to flat-coordinate propagation with scalar mass M(z)=a(z)m(z). This makes the physical relation to the metric explicit. A shared scalar measure multiplying the full symmetrized Dirac action, by contrast, cancels after canonical normalization and cannot by itself generate a relation between gauge contrast and physical fermion response.

At an artificial cut, chi is continuous, while the gauge connection and its weighted flux are continuous. The former independent junction kinetic terms and complex bridge are replaced by this derived propagation law. If a finite region is eliminated, its exact response must be retained. This replaces boundary coefficients with the specified parent geometry and mass data; it does not prove those data are themselves unique.

For a massless central connector of length d, eliminating its interior gives

\[
 k_{Js}(p)=k_{Jl}(p)=\frac{\tanh(pd)}p,\qquad
 |\lambda(p)|=\operatorname{sech}(pd),
 \qquad (p k_J)^2+|\lambda|^2=1.
\]

The same connector supplies the gauge kernel

\[
 N_{G,J}(p)=\rho p
 \begin{pmatrix}\coth(pd)&-\operatorname{csch}(pd)\\
                 -\operatorname{csch}(pd)&\coth(pd)\end{pmatrix}.
\]

These are derived cross-sector operator relations. They fix momentum dependence and higher derivatives, rather than just three constants at zero momentum. A finite connector has two gauge entrance values; an exact hard weld is only its zero-length limit. Its determinant cap must also be retained.

An endpoint collar gives the similarly explicit relation

\[
 K_F(p)=\frac{\tanh(pd)}p,\qquad K_G(p)=\rho K_F(p)
\]

in its allowed gauge channel, together with a complementary gauge response rho p coth(pd). Dropping that complementary response or replacing these functions by independent constant kinetic terms changes the full operator. The [geometry analysis](COMMON_ORIGIN_WILSON_2026-09-09_GEOMETRY.md) supplies the complete matching and positive domains.

The absence of microscopic actions at the actual physical boundaries is an explicit minimal matching assumption. Smoothness alone removes an artificial seam; it does not forbid every boundary counterterm. No gravitational field equation or ultraviolet completion has been supplied for the chosen background.

## 2. Why the complete geometric parent necessarily selects pi

For one rotating fermion pair, the ordered Euclidean transfer through the full geometry has the form

\[
 T_F(p)=\begin{pmatrix}a&b\\c&d\end{pmatrix},\qquad
 ad-bc=1,\qquad b,c>0\quad(p>0).
\]

Positivity follows from the positive off-diagonal entries of its local first-order generator, even when the real scalar mass changes sign. Applying the actual physical endpoint projectors gives the full characteristic

\[
 D_F(p,x)=bc+x,\qquad x=\sin^2(\theta/2).
\]

Thus its negative-log fermion energy strictly decreases toward x=1. This is an exact full-operator statement, not an approximation based on a guessed relation among the old boundary coefficients. In the massless constant case, bc=sinh^2(pT), with T including every collar and connector.

Independently, the common-trace gauge problem has a positive scalar physical-end Dirichlet-to-Neumann matrix [[A,-B],[-B,C]], with AC>B^2. Restriction to the actual 21- and 12-dimensional far gauge subspaces gives the full angular determinant

\[
 [1+F_W\sin^2\theta]^2[1+\tfrac85F_W\sin^2\theta],
 \qquad F_W=\frac{B^2}{2(AC-B^2)}>0.
\]

The gauge/normal/ghost index remains eight, giving the complete real relative weight 3/2. Hence the gauge energy is nonnegative and vanishes at both enhanced endpoints. Summing the 24 physical Dirac pair factors gives

\[
 \boxed{V(x)>V(1)\quad\text{for every }0\le x<1.}
\]

The pi endpoint is the unique angular global minimum and has strictly positive angular curvature. The proof covers every regular positive common profile and every real parent/family-scalar mass profile in the transparent domain. Exact free collars and connectors stay inside this obstruction. It does not classify every possible higher-energy metastable local extremum.

There is a useful conditional consequence for profile stabilization. Adding any theta-independent stabilization functional of these same profiles cannot produce a broken joint ground state, provided the admissible profile set is the same at every angle: any proposed broken configuration is lowered by keeping its profile fixed and setting theta=pi. This does not establish that a stabilized joint minimum exists, and it does not cover additional sectors with their own angle-dependent determinants.

For the unit-density massless normalization with total length T=1.25 L0, the exact result is

\[
 [V(\pi)-V(0)]L_0^4=-0.3752000839\ldots,
 \qquad V''(\pi)L_0^4=0.2188781246\ldots>0,
\]

while V''(0)L0^4=-0.1739800478.... These follow from zeta integrals and were independently checked numerically. The pi vacuum preserves an enhanced electroweak gauge algebra; it is not the desired broken vacuum. The aligned chiral zero modes exist at theta=0, but the full characteristic is nonzero at zero momentum when x>0.

The [fermion transfer proof](COMMON_ORIGIN_WILSON_2026-09-09_FERMIONS.md) includes the determinant caps, zero-mode count, positivity and integrable transfer bounds. It also explains why simply changing a scalar mass profile cannot supply the missing angular competition.

## 3. Second construction: one heavy vectorlike junction mediator

We also constructed a genuine local matching mechanism with a four-dimensional heavy Dirac multiplet Q at the H-preserving junction. Its mass M>0 and two mixings mu_s,mu_l couple it to the short left source and long right source. A family triplet is included when maintaining the common family symmetry. These are additional physical fields, not a relabelling of the old spectrum.

The exact Schur elimination yields

\[
 \delta k_s(p)=\frac{|\mu_s|^2}{p^2+M^2},\qquad
 \delta k_l(p)=\frac{|\mu_l|^2}{p^2+M^2},\qquad
 |\delta\lambda(p)|=\frac{M|\mu_s\mu_l|}{p^2+M^2},
\]

and therefore the derived relation

\[
 |\delta\lambda(p)|^2=M^2\delta k_s(p)\delta k_l(p).
\]

The same heavy field induces equal-ideal contributions to a **junction-local** gauge kinetic term. It does not induce a bulk density merely by being attached to a bulk field. Its pure heavy determinant is angle independent at the flat Wilson background; the angle dependence of the mixed system is retained in the Schur block. The full determinant identity is required for physical spectra and prevents double counting.

This construction has three decisive limitations:

* A free M together with the two mixing magnitudes can reproduce arbitrary positive low-energy k_s,k_l and |lambda|. The identity reduces their freedom only after M and the bare matching terms are separately restricted.
* Locality leaves the far-boundary coefficients and four bulk gauge densities independent. The matched-far-product class still selects pi even with this exact momentum-dependent junction kernel.
* With a nonzero tree gauge action, inserting the one-loop induced gauge term into the gauge vacuum determinant changes the vacuum first at two loops. Promoting that term to a leading kernel requires a different declared matching or resummation scheme and a new boundary domain.

The [microscopic matching audit](COMMON_ORIGIN_WILSON_2026-09-09_MATCHING.md) gives the local action, exact heavy determinant, threshold coefficient, parameter count and surviving counterexample. It distinguishes relations among induced terms from those among total renormalized coefficients. Functional matching of heavy fermions also requires the corresponding vertices and higher operators; a free momentum kernel alone is insufficient for external-gauge amplitudes. [Ellis et al., The Fermionic Universal One-Loop Effective Action](https://arxiv.org/abs/2006.16260), [Fuentes-Martin et al., Integrating out heavy particles with functional methods](https://arxiv.org/abs/1607.02142).

## 4. What would change the result

The calculation identifies the missing kind of operator, rather than another scalar coefficient to adjust. Transparent propagation of a parent-scalar Dirac operator has a positive transfer and the affine characteristic bc+x. A successful completion must change that internal or chiral response, or change the physical inventory/domain, while deriving the new response from its microscopic data.

One concrete direction outside the theorem is a far-boundary vectorlike mediator. Its positive source response can be K_F(p)=|mu|^2/(p^2+M_B^2). Unlike a free same-source collar, p K_F can exceed one, precisely when |mu|^2>2M_B. It can therefore change the reflection sign in a momentum band. This is an identified mechanism to test, not a selected vacuum: it adds fields and leaves a mass and mixing to be determined. Locating such a field at a far symmetry-breaking boundary also changes the matching problem from the H-universal junction example above.

An internal matrix background or an enlarged parent with derived chiral boundary structure is another possible changed operator. Arbitrarily specifying such a background would simply restore coefficient freedom. The next construction must derive the relevant far response and its relation to the gauge metric, retain all added modes and matching terms, and then recompute the vacuum. No existing proof supplies a successful model of that kind yet.

## 5. Verification and scope

The [checker](COMMON_ORIGIN_WILSON_2026-09-09_CHECKS.py) and [result](COMMON_ORIGIN_WILSON_2026-09-09_RESULT.json) implement the frozen [registration](COMMON_ORIGIN_WILSON_2026-09-09_REGISTRATION.md) and [connector addendum](COMMON_ORIGIN_WILSON_2026-09-09_CONNECTOR_REGISTRATION.md). All 34 controls pass, including source/input preservation checks. They compare full first-order multi-interface fermion matrices and full 33-dimensional gauge matrices against the reductions, test ordered noncommuting mass profiles, verify the exact connector and mediator identities, compare a smooth-profile ODE with converged segment transfer, and independently reproduce the massless zeta constants.

The largest full-matrix discrepancies are approximately 1.6 x 10^-15 for fermions and 1.5 x 10^-13 for gauge fields. The final smooth-profile transfer discrepancies are 1.34 x 10^-9 and 1.45 x 10^-10. An initial midpoint approximation did not meet the required absolute tolerance; deterministic refinement resolved it without changing the profile or tolerance, as recorded in the [execution log](COMMON_ORIGIN_WILSON_2026-09-09_RUN_LOG.md). The continuous vacuum result follows from the analytic sign proof, not these finite controls. No vacuum parameter scan or observed-angle fit was performed.

Independent review identified one numerical coverage gap: the separate finite-connector matrix test explicitly checked fermions, while gauge matrices had been checked for the main profiles. The [supplementary registration](COMMON_ORIGIN_WILSON_2026-09-09_VALIDATION_REGISTRATION.md), [source](COMMON_ORIGIN_WILSON_2026-09-09_VALIDATION.py) and [result](COMMON_ORIGIN_WILSON_2026-09-09_VALIDATION.json) close it without changing the original experiment. The full 83-dimensional gauge form retains both connector entrance values; its 50-dimensional interior cap is angle independent, and its Schur complement agrees with the physical 33-dimensional interval form within 1.8 x 10^-15. All 12 supplementary controls pass, for 46 controls in total.

The [independent review](COMMON_ORIGIN_WILSON_2026-09-09_REVIEW.md) checks the construction, multiplicities, matching, scope and saved results. These are leading real one-loop angular conclusions on fixed backgrounds. They do not complete metric stabilization, the omitted scalar/PQ/gravity sectors, realistic family masses, physical pole matching or a radiatively protected ultraviolet theory.

The substantive progress is an exact common-origin construction and a precise obstruction to its success. We now know that shared scalar geometry and a universal junction mediator are insufficient; a predictive completion must determine a different far-boundary or internal chiral response rather than merely correlate the old scalar seam coefficients.
