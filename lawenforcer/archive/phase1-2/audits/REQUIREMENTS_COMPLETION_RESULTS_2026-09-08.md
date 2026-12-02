# Completion requirements: calculated contributions and remaining physical input

8 September 2026. Successor to [the photon and vacuum pass](PHOTON_MATCHING_RESULTS_2026-09-08.md). This pass retains the selected S2 action, physical parameter marking, adopted v2 fermion convention and conditional theta*=1, b=1 reference. It introduces no fitted coefficient, species, numbered gate or release. Earlier audits and frozen inputs remain historical artifacts.

The calculation advances three previously missing loop contributions and proves that the proposed lower-observable requirements cannot uniquely determine the remaining scalar--photon matching. A complete observed vacuum, full interacting quantum regulator and UV completion are not established.

## 1. The conditional neutral messenger Casimir is complete

[The new derivation](NEUTRAL_VACUUM_COMPLETION_2026-09-08.md) includes every finite graph and base image of the conditional complex-Q Neumann determinant after its two local zero-image heat terms are subtracted. It adds both the zero graph winding with nonzero base images and the endpoint base-image contribution omitted from the prior graph-winding calculation. This is one factor in a mixed Schur decomposition; the complementary factor must be included once to obtain the coupled determinant.

For m L0=2, b=1 and all Einstein-frame periods P_i=2 pi L0, the computed values are

    L0^4 V_Q,Cas       approximately -0.00090044650274555754,
    L0^4 partial_b V   approximately +0.007731505650251583,
    L0^4 P_i V_(P_i)  approximately +0.000000223484114571808.

The explicit omitted-energy bound is below 1.557e-19 L0^-4, separate from arithmetic rounding. Derivative convergence is diagnostic, not a derivative-tail certificate. Each period derivative is strictly positive by the heat-integral representation. Therefore rho+p_i=-P_i V_(P_i)<0 for this contribution. A local covariant counterterm evaluated at the same flat constant-field background cannot alter rho+p_i: a vacuum term contributes rho+p_i=0, and curvature or derivative terms have vanishing first variation there. Cancelling the energy leaves nonzero pressure in every direction.

This proves an obstruction for this conditional factor alone. Cancellation by other quantum sectors, a changed stationary solution or evolving geometry remains possible. [Independent review](NEUTRAL_VACUUM_COMPLETION_2026-09-08_REVIEW.md) accepts the normalization, sign theorem, energy tail and numerical sum.

## 2. Actual charged matter now contributes to the vacuum equations

[The charged vacuum calculation](CHARGED_VACUUM_COMPLETION_2026-09-08.md) integrates exact full-interval determinants with vacuum colour weights (1,3,3). It also constructs the full 28-dimensional real electroweak endpoint matrix for all eighteen bulk components, including neutral massive towers that cannot appear in photon loops. The finite endpoint determinant represents the entire interval spectrum.

At theta=1 relative to pi/2, in the declared zero-base-image prescription:

| Contribution | L0^4 Delta V | L0^4 partial_theta Delta V |
|---|---:|---:|
| All charged fermions | -0.05550766 | +0.08427467 |
| Minimal paired electroweak gauge/sigma/ghost sector | -0.01085496 | +0.03427621 |
| Retained sum | -0.06636262 | +0.1185509 |

The fermion angular derivative is an actual contribution to the fixed-action tadpole. The gauge derivative is the minimal paired contribution: its off-shell selector and unpaired scalar insertions remain to be included. The relative radius derivative is approximately +0.3396104 L0^-4; it is a difference of tadpoles, not an absolute radion force. These results do not supply finite local potential matching or nonzero spatial Poisson images.

The omitted exact minimal gauge energy integral above p_J L0=18 is bounded by 3.076e-13 L0^-4. Fermion convergence is proved analytically but its numerical tail constant is not evaluated; cutoff, precision and quadrature comparisons are diagnostics. The displayed decimals are estimates, not certified physical predictions.

## 3. The omitted primitive scalar--photon insertion is calculated

[The exact selector calculation](SCALAR_PHOTON_COMPLETION_2026-09-08.md) restores the ordered Wilson Hessian in the actual joint charged A1 domain. The zero-energy long-bulk inverse has an elementary Green kernel; integrating it against the ordered Hessian gives the entire tower trace

    Tr_complex(A1^-1 Hess w)=-2 cos(theta)/sin^2(theta),
    partial_theta Z_selector=-kappa cot(theta*)/(12 pi^2).

At theta*=1 this adds -0.00542146532120596 kappa to the soft photon angle coefficient. Together with the previously calculated minimal gauge and charged fermion contributions,

    partial_theta Z_(named charged blocks+selector)
        =-2 cot(theta*/2)/(3 pi^2)+(21-2 kappa) cot(theta*)/(24 pi^2).

At theta*=1 this is approximately -0.0667194025317854-0.00542146532120596 kappa. The physical Spin(5) metric is -Tr_5. The auxiliary rotation basis uses -Tr_5/2, so each dynamical generator requires a factor 1/sqrt(2). Independent review caught and repaired this normalization before promotion. The physical tree Wilson field is h=sqrt(2) delta_theta/L0; its soft derivative is (L0/sqrt(2)) partial_theta Z. No kappa value was fitted.

This completes the specified missing primitive charged-scalar insertion, retaining every graph mode and the independent sigma domain. It is a fixed-chart background-Feynman coefficient at zero external momenta. The physical on-shell amplitude still requires finite matching, full momentum dependence, quantum scalar mixing and external-state normalization. This photon trace also does not evaluate the separate selector vacuum integral. See the [independent review](SCALAR_PHOTON_COMPLETION_2026-09-08_REVIEW.md).

## 4. Why calibration and vacuum conditions do not finish matching

[The matching obstruction](MATCHING_COMPLETION_OBSTRUCTION_2026-09-08.md), independently [reviewed](MATCHING_COMPLETION_OBSTRUCTION_2026-09-08_REVIEW.md), supplies a full-gauge invariant local comparison term multiplying only the tangential curvature action by h(b), with h(1)=0. It leaves the mixed-curvature coefficient, all essential identifications and every nonlinear natural graph row unchanged. At the zero-field reference it begins at cubic field degree, preserving the complete quadratic action, all tree poles and residues, vacuum, stress and absolute photon calibration.

The actual electromagnetic embedding nevertheless gives

    Delta Z_gamma(b)=(17/3)b h(b),
    Delta Z_gamma'(1)=(17/3)h'(1),
    Delta g_i=(17/3)h'(1) v_i/Z_star,

where delta b=v_i phi_i is the actual normalized scalar radius component and Z_star the calibrated photon coefficient. The local transverse scalar--two-photon vertex changes. Choosing h as any finite polynomial in tanh(log b), with coefficient absolute sum less than one, supplies arbitrarily many independent parameters while maintaining positive tangential coefficients for every b>0.

At formal one-loop order, adding hbar times this comparison term preserves the named one-loop lower-observable conditions but changes the one-loop mixed vertex. This is not an all-order equality or a UV realizability theorem. The required roughly 92% shift of the reference photon coefficient is also not automatically a controlled perturbative correction.

Thus even successful photon calibration, vacuum matching and pole stability leave at least one independent mixed-vertex datum or microscopic matching rule necessary. If the entire coefficient function is unrestricted, finitely many measurements do not determine all its higher scalar vertices. The comparison term is not adopted as a new fitted S2 interaction.

## 5. Requirements that remain genuinely open

| Requirement | Concrete remaining work or input |
|---|---|
| Absolute physical calibration | Supply finite gauge and potential matching conditions or a microscopic rule; determine the physical scale and reference parameters; establish accuracy of the resulting coupled fit. Momentum or angle subtraction does not provide these constants. |
| Complete physical scalar--photon amplitude | Combine the primitive insertion with all remaining scalar mixing, external-state normalization and finite matching. The independent derivative coefficient above requires its own datum or rule. |
| Coupled quantum vacuum and stress | Include the full off-shell gauge selector/unpaired scalar contribution, neutral Real/Pfaffian fermions, coefficient/Wilson/PQ/radion/metric Hessians and complementary Schur factors; retain finite-torus images and state/contour data; solve energy, all tadpoles and all pressure equations together. |
| Full interacting quantum regulator | Construct the physical mixed Hessian and boundary ghost/BV domain, gravitational contour and determinant phases; establish regulated identities and their restoration. The positive auxiliary heat operator alone does not do this. |
| UV completion | Supply and validate a microscopic definition or a controlled continuum limit, including scale dependence and quantum constraints. Neither finite determinants nor the finite-state gravitational transport establish that limit. |

No unique choice of the missing physical input follows from the existing calculations. Specifying it is a theory-selection step. The result of this pass is a more complete conditional calculation and a precise obstruction to claiming closure from the supplied requirements.

## 6. Review, preservation and manuscript delivery

The scalar insertion has 27 author controls and seven independent exact controls. Charged vacuum has eleven author controls and five independent decomposition controls; conditional neutral Casimir has thirteen author controls and four independent signed-image checks. The matching obstruction has 22 exact transcription controls and a separate root variational review. These finite checks support implementation and normalization; the written continuum proofs and their hypotheses carry the mathematical conclusions.

All four [scalar](SCALAR_PHOTON_COMPLETION_2026-09-08_REVIEW.md), [charged vacuum](CHARGED_VACUUM_COMPLETION_2026-09-08_REVIEW.md), [neutral Casimir](NEUTRAL_VACUUM_COMPLETION_2026-09-08_REVIEW.md) and [matching](MATCHING_COMPLETION_OBSTRUCTION_2026-09-08_REVIEW.md) reviews accept their stated scopes. The current canon is updated. The working monolith contains section 3.19, pages 50–53, in the 491-page PDF.

[Validation](REQUIREMENTS_COMPLETION_VALIDATION_2026-09-08.json) records frozen-input and historical-artifact hash preservation, local links, review evidence and visual inspection. The [new build record](../paper/MONOLITH_REQUIREMENTS_COMPLETION_BUILD_2026-09-08.json) preserves the earlier build records, reports no new overfull widths or undefined references, and verifies the delivery mirror. No numbered gate or frozen release is changed.
