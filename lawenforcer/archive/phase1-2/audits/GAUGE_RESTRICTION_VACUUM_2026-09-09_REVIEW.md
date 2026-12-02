# Independent review of the gauge-restriction vacuum result

9 September 2026. Read-only review of the new main report, registrations, model, checker, 42-control result, separate 22-control validation, and gauge/fermion analytic notes. The physical-restriction and fermion-existence analyses were independently checked during their construction and are reassessed here against the final claims. No scientific parameter scan or numerical integration was rerun by this review.

**Verdict: no blockers.** The 64 recorded controls pass, the reported numbers agree with the saved outputs, and 19 direct input/source hash comparisons match. The result admits a resolved stable interior angular vacuum within the common-trace family, while correctly leaving the contrast and fermion coefficients as inputs. The analytic existence proof is stronger than a numerical witness but does not determine those inputs. The separate gauge-only counterexample theorem is correct for positive minimal gauge densities with the retained fermion freedom.

## 1. Actual restriction and physical claims

On the existing R=(4,4), the unweighted trace is exactly twice the sum of the registered SU(4) and Spin(5) invariant forms. Applying one such trace separately to each edge therefore reduces four positive bulk densities to two. Their common scale cancels from the relative Gaussian angular potential, leaving one contrast. The aligned tree matching relation g_C^(-2)=g_W^(-2)=Z, g_Y^(-2)=5Z/3 and sin^2(theta_W)=3/8 follows from that imposed trace, not from vacuum selection.

The report correctly identifies the trace prescription as an additional action principle. H has two nonisomorphic simple ideals and does not itself enforce the equality. Neither its hard weld, ordinary proper-length integration nor the unequal graph endpoints determines the edge contrast. Equal integrated edge strengths fixes r=4 only after its additional matching condition is adopted. The Spin(11) discussion explicitly acknowledges its extra gauge and ordinary complex fermion components, rather than importing an enlarged symmetry while retaining the old determinant inventory.

The primary-source references are used as precedents for spectral-action matching and independent boundary couplings. They are not presented as constructions or counterterm computations for this graph. The report makes no speculative claim that an inducing sector, transverse geometry, smooth seam or ultraviolet completion has already fixed the contrast. The restriction note's earlier unresolved sentence about factorwise seam equality has been updated: the new gauge theorem now excludes that case through its equal-Spin(5)-density condition.

## 2. Gauge implementation and unchanged fermions

The new model imports precisely the preserved protected-parent fermion model because this experiment changes only the gauge densities. It does not import the older mixed-source-junction theory. The positive source domains, angle-independent fermion cap cancellation, spinor half angle, 24 physical Dirac-pair factors and coefficient -24/(4 pi^2) remain those already derived and checked for the current H hard weld.

The gauge implementation changes both bulk metrics and all corresponding endpoint contractions. Its unrestricted finite matrix has 25 common junction values, 21 short-far values and 12 long-far values. The off-diagonal blocks contain rho_e times the actual inclusions, and each far diagonal block is the density-weighted Gram matrix. In particular, hypercharge is not assigned an unweighted projector when its SU(4) and Spin(5) components have different densities. Both far caps remain in the full 58-dimensional matrix and cancel only in the same-input angular ratio.

The general reduced F_W,F_Z in MODEL agree algebraically with the preceding weighted gauge derivation. The stable expression coth(pL)-tanh(pL)=4 exp(-2pL)/[1-exp(-4pL)] is implemented correctly. The paired gauge/normal/ghost radial coefficient is still +3/(16 pi^2); the charged exponent two already counts its two real directions. No extra sigma or elementary Higgs determinant is added.

There are 45 independent matrix-ratio anchors: five prescribed density tuples, three momenta and three angles. They include a genuinely unequal ideal-and-edge tuple as well as the large common-trace contrast. Their maximum discrepancy is 2.3163693186e-12. Positivity follows from the variational form and positive densities, independently of the finite logarithmic comparisons.

## 3. Independent analytic checks

The exact contrast identity

    F_W=chi/{2[sinh^2(pT)-(1-chi)sinh^2(p(L_l-L_s))]},
    chi=4r/(1+r)^2,

has the correct normalization and yields reciprocal-contrast invariance. The ratio sinh(|d|t)/sinh(t) decreases from |d| to zero, giving the stated sharp lower and upper multiples of the homogeneous factor. The weighted neutral ratio is correctly bounded between one and two. Equal edge contrast alone gives rho_e4=gamma rho_e5 and F_Z/F_W=(nu gamma+2)/(nu gamma+1); the fermion note was corrected to require gamma=1 for its specific 8/5 multiplier. The common-trace numerical family satisfies that stronger condition.

The new equal-Spin(5)-density obstruction is valid even with arbitrary positive SU(4) densities. The identity h(1/2)=1581 zeta(5)/2048 follows from Re Li_5(i)=-15 zeta(5)/512. Concavity on [0,1/2] gives gauge coefficient 9h(1/2)/4 multiplying x(1-x)/(pi^2 T^4). Subtracting the full 24-pair fermion chord-loss bound gives exactly

    (85653/8192) zeta(5)-9 zeta(3).

Its displayed finite-sum/integral-tail estimate gives the positive rational lower bound 11816795318351/728314675200000. These steps are analytic and retain the earlier constant-scalar-mass extension. They do not exclude metastable interior minima above the endpoints.

The finite-contrast tests are sufficient inequalities, not necessary phase boundaries. For r=4 and the registered length ratio, chi=16/25 and d=3/5 give F_W/F0 between 16/25 and 25/34. At the midpoint, the two concavity interpolations at 8/25 and 64/125, minus the sharp fermion envelope, give exactly 24831 zeta(5)/(409600 pi^2 T^4)>0. This excludes the midpoint as a global minimum; it does not exclude all other interior angles. The report preserves that distinction and does not promote its 206 negative r=4 searches into an all-coefficient theorem.

The existence proof was independently checked through its finite bracket and stability argument. Its large-b integral estimate is below -29/8000, while the finite-b correction is bounded by 7 zeta(3)/(4b)<1841/(864b). Thus I(1000)<-1291/864000, opposite to I(1/10)>0. Continuity supplies at least one finite equal-energy b*. Strict fermion convexity and finite endpoint first derivatives then give a unique nondegenerate interior fermion minimum. Uniform gauge energy/first-derivative suppression and interior second-derivative suppression at sufficiently extreme finite contrast preserve its unique interior global minimum. Continuity gives an open successful neighborhood. This does not identify a numerical contrast threshold or a physical origin of b*.

The gauge-only counterexample has the stated exact scope. For every finite positive density tuple admitted by any nonempty restriction solely on those minimal gauge coefficients, the retained fermion class allows matched positive far products and a finite nonzero bridge. Then F(x)>F(1) for x<1, whereas G(x)>=0 and G(1)=0. The symmetric pi endpoint is the strict global minimum. The response-difference sign remains valid with arbitrary real constant H/family-scalar masses. This is a theorem about that surviving action freedom; it does not prohibit restrictions jointly affecting fermions, added gauge operators, changed fields or another domain.

## 4. Numerical tables and normalization

The saved result contains all 1854 prescribed cases, with 206 fermion inputs at each of nine contrasts. Both reciprocal extreme contrasts, 1/256 and 256, have one detected interior lowest point and two detected interior local minima. Every other listed contrast has zero of either. Reciprocal realizations give the same angular potential in this family and are not independent mechanisms.

The unaltered-grid witness has eta=.1, a=1, b=.3 and lambda=1. At r=256 its saved values are

    theta*=0.3872887334747793,
    V(theta*)-V(0)=-8.45211446252898e-6,
    V''(theta*)=3.45068943096994e-4,
    V(pi)-V(0)=7.48655826484446e-4,

in the report's L0 units. The two endpoint curvatures are negative. These values and their signs agree with the report. They are resolved numerical evidence for a stable interior angular minimum below both symmetric endpoints. The finite stationary-point search is not a directed certificate that it found every stationary point or determined the exact global minimizer.

For rho_l5=1 and r=256, f^2=2/(L_s/r+L_l)=1.998048780487805, and V''/f^2=1.7270296224336864e-4. At reciprocal contrast with the same long density, f^2=.03076923076923077 and the curvature mass differs, despite the identical angular potential. The report correctly distinguishes the tree Wilson metric, static curvature mass and a quantum pole.

The explicitly balanced diagnostic has b*=.823675459215441, with endpoint-energy residual -2.2231322244e-18. Its .99, 1 and 1.01 perturbations have angles 2.0381935603, 1.2872031074 and .9141821049, and respective energy advantages 3.0614671056e-5, 4.9421012274e-4 and 2.2049319260e-4. All have positive radial curvature. Every displayed table entry agrees with the saved result. This is a diagnostic parameter intervention, not a derived physical coefficient or an observed fit.

The reported balanced-slice local thresholds, r=80.7167259186 and 165.0365770008, agree with the separate validation. They are zeroes of endpoint curvatures. The original detected-ground-state bracket [64,256], and its reciprocal, remain unresolved; neither local threshold is presented as an exact global coexistence boundary.

## 5. Verification closure and hashes

All 42 original controls and all 22 separate validation controls pass. The maximum recorded order-64/order-128 difference across all 1854 cases is 2.6922908347e-15. The r=1 slice reproduces the preserved experiment within 1.7763568394e-15. These are finite consistency checks with the stated classification and stationary-point algorithm.

The original adaptive branch covered the balanced diagnostic and its one-percent perturbations, but omitted the two unaltered-grid positive witnesses. The supplementary registration explicitly identified that omission. The separate validation covers both witnesses, their endpoints, midpoint and detected stationary points, including first x derivatives and interior second derivatives. Its maximum discrepancy is 4.2233360906e-14. Across both original and supplementary adaptive sets the maximum is 5.8169614958e-14. The witness advantages and curvatures are well separated from these measured discrepancies.

The previous absolute omitted angular-energy bounds, 4.8774e-24 in the infrared and 6.3098e-31 in the ultraviolet, remain valid for this common-trace family: its gauge factors only decrease from their homogeneous values, and the fermion operator is unchanged. These are not bounds on floating arithmetic, finite quadrature or differentiated endpoint quantities. The report appropriately keeps them separate and does not label ordinary adaptive estimates as interval enclosures.

A fresh direct hash audit checked every input hash listed in the original and validation outputs, together with both checker-source hashes: 19 comparisons, zero mismatches. The preceding protected-parent model, checker, result, validation and domain evidence are preserved. The analytic existence and obstruction proofs remain distinct from the 64 finite controls.

## 6. Programme conclusion

The main report and its numerical tables correctly distinguish an admissible escape, an added restriction on the gauge action, a physically determined coefficient, a static angular minimum and a complete coupled vacuum. The common trace has a concrete tensor origin and parameter reduction, while the large contrast remains unexplained. Equal integrated strengths is a separate declared hypothesis, currently negative on the registered grid and analytically excluded at its midpoint only.

No complete scalar/PQ/radion/gravity successor, realistic flavour spectrum, quantum pole or radiatively protected ultraviolet matching construction is claimed. The gauge-only obstruction shows why the next restriction must also address the retained fermion freedom if the objective remains unavoidable electroweak breaking. A construction jointly determining the gauge metric and relevant fermion response is a prospective research target, not an established origin asserted by this result.
