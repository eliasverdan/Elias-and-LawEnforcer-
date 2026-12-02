# Interacting regulation, coupled quantum vacuum and continuum construction

8 September 2026. Successor to [the requirements-completion pass](REQUIREMENTS_COMPLETION_RESULTS_2026-09-08.md). This pass directly tests the three requested quantum constructions in the selected S2 theory. New counterterms and quantum prescriptions are identified explicitly; none is silently fitted or appended to the leading classical action. Earlier numerical gates, frozen inputs, audit records and benchmarks remain unchanged.

The three full objectives are not established by this pass. The results below construct further components and expose failures of specific proposed continuations. A formal expression, finite checker or successful subtraction is not labelled a complete interacting quantum theory.

## 1. Physical reference gauge/BV propagation and a new interacting counterterm

[The regulator construction](INTERACTING_REGULATOR_CONSTRUCTION_2026-09-08.md) uses the actual joint gauge/sigma differential and its adjoint boundary row. The gauge map R and physical invariant Hessian E obey ER=0. The corresponding minimal linear BV differential, with blocks R,E,-R†, is nilpotent. Its positive paired heat operator and homotopy satisfy

    Q h_(epsilon,T)+h_(epsilon,T) Q=exp(-epsilon H)-exp(-T H).

The odd symplectic pairing is retained and the induced graded-symmetric contraction has the correct positive transverse covariance E^-1 when the cutoffs are removed on the complement. This is a full-tower free gauge/BV propagator construction and a conditional transport identity for quantum-master defects. It does not establish vanishing of the full interacting defect or construct the gravity/PQ/Real-fermion measure and phase.

One actual interacting one-loop calculation now shows why renormalizing only the original finite list of S2 parameters is insufficient. Its 312 real coefficient fields have a six-orbit product potential P(c) of degree twelve. With canonical coefficient fluctuations, X=m_C² Hess(P)/(2D_*), the necessary scalar logarithmic subtraction depends on Tr X². Its leading term is

    Tr X² = (15552 m_C^4/D_*²) ||c||^20 + lower degree terms.

The original degree-twelve potential and fixed coefficient metric cannot absorb this by their finite parameter renormalizations. A field redefinition can move such terms into additional derivative interactions, not remove the need for new EFT structures. The divergent term is calculated; its independent finite coefficient remains matching input. No scalar amplitude outside the reference chart is needed to prove polynomial nonclosure on an open neighborhood.

## 2. The complete primitive electroweak selector vacuum insertion

[The vacuum construction](COUPLED_QUANTUM_VACUUM_2026-09-08.md) evaluates the missing selector tadpole for all charged and neutral massive electroweak scalar/sigma modes, using the full momentum-dependent physical A1 inverse. The unpaired harmonic Wilson pole is projected exactly and its actual massive real-scalar loop is included separately. This closes the named omission in the earlier minimal gauge tadpole.

For dimensionless p=p_E L0, the massive real trace has the exact form

    T_massive(p)=-3 cos(theta*)/(2p²)+R_all(p),

where R_all decays exponentially. The actual projectors cancel all additional algebraic reflection terms in this insertion. In the stated graph-first sharp base cutoff it requires

    V_theta,div=3 kappa sin(theta*)cos(theta*) Lambda²/(32 pi² L0^4).

A base-local invariant potential counterterm cancels this jet. Its value at the old vacuum vanishes while its angular derivative does not, so an energy subtraction alone cannot supply it.

After the declared power subtraction, the finite massive contribution at theta*=1 is approximately -0.002581970196 kappa/L0^4. Including the unpaired physical Wilson mode in MS-bar at mu L0=1 and the earlier charged fermion/minimal gauge terms gives the retained stationary equation

    0 = L0^4 U_finite,theta + f(kappa) + L0^4 T_remaining,
    f(kappa)=0.1185509-0.002581970196 kappa
                +kappa²(0.003057917669 log kappa-0.004113533760).

The computed global minimum of this displayed function is approximately 0.1037323 at kappa approximately 2.719501. This minimum is a diagnostic, not a fitted parameter. An analytic coefficient-box theorem proves positivity with a large margin for explicitly bounded coefficients near these estimates. Certification that the inherited exact coefficient integrals lie in that box remains open, so the exact-S2 exclusion is not overstated. In the tested subtraction subclass, varying kappa alone is strongly indicated to be insufficient; independent finite matching or other sectors must contribute.

This calculation is local R4/zero spatial image. It supplies the complete primitive electroweak insertion and harmonic scalar, not neutral Real-fermion, PQ, metric, arbitrary-background or finite-torus completion.

## 3. An actual coupled vacuum stress calculation

[The coupled scalar calculation](COUPLED_SCALAR_CASIMIR_2026-09-08.md) diagonalizes the full positive radion/real-Q Hessian on its actual sourced natural domain and sums its finite spatial Casimir. This replaces the earlier conditional real-Q determinant by its genuine coupled block; the imaginary-Q/PQ factor remains conditional.

The exact variational restriction beta=0 gives the eigenvalue interlacing lambda_n<=nu_n<=lambda_(n+1), where nu_n are the uncoupled Neumann messenger eigenvalues. Consequently

    0<Tr exp(-s K_coupled)-Tr exp(-s H_N)<=exp(-s lambda_0).

This proves that the complementary radion Schur factor adds a strictly negative rho+p_i. It cannot cancel the earlier conditional messenger pressure. The proof retains every graph mode and does not depend on a finite spectrum fit.

At the existing ML0=1, mL0=2, mrL0=.6, equal-source reference and all P_i=2 pi L0, the full real coupled block has

    L0^4 V_spatial                 approximately -0.00005727926969394645,
    L0^4 sum_i P_i partial_Pi V    approximately +0.0003699643971653311.

Together with the still-conditional imaginary-Q factor, each direction needs an opposite contribution of approximately 0.000123433207779063 L0^-4 to rho+p_i. Local covariant vacuum matching at the same flat constant-field background cannot supply that combination.

This is a finite-volume difference at a fixed background, not the absolute renormalized potential or its off-reference radion tadpole. The entire infinite-base contribution is subtracted consistently. Explicit graph and image tail bounds accompany the calculation; ordinary arithmetic is not claimed to be a directed enclosure.

## 4. Occupation-continuum quantum constraint and a failed graph continuation

[The continuum construction](UV_CONTINUUM_CONSTRUCTION_2026-09-08.md) removes the occupation cutoff at every fixed finite graph-form cutoff. The previously selected real constraint

    Psi''+c[-Delta_f+V(tau)^2 sum_i omega_i^2 f_i^2]Psi=0

has a common positive oscillator form, finite-energy evolution and a conserved positive Klein--Gordon norm on the transported initially positive solution subspace. This is an infinite-dimensional solution space; the result no longer relies on a finite occupation matrix. The selected volume clock, quadratic matter approximation, graph cutoff and initial positive-subspace prescription remain explicit.

The full graph continuation of the proposed common reference oscillator representation fails a new exact necessary test. The actual equal-source model contains infinitely many dark odd messenger modes with omega_n^2=m^2+(n pi/L0)^2. A finite volume change squeezes every such mode by the same amount:

    beta_n=sinh(Delta tau/2).

The antilinear block is not Hilbert--Schmidt. Nested instantaneous squeezed vacua are not Cauchy in the reference Fock space. More strongly, after any scalar vacuum-energy subtraction the squared two-particle norm of the constraint acting on the reference vacuum grows as N^3. Thus scalar subtraction cannot produce convergence on a common core containing that vacuum.

This rejects the specified instantaneous/common-vacuum-core continuation. It does not reject every representation or prove that the actual transported WDW evolution has the same Bogoliubov coefficients. A time-dependent canonical rescaling requires its volume-momentum connection and a new continuum representation; dropping those terms is not a repair. The next microscopic candidate must pass a true operator/domain and state-convergence test.

## 5. Meaning of completion

No observed coupled quantum vacuum or UV-complete quantum gravity follows. The remaining physical construction requires a renormalized interacting domain and gauge identities, the full scalar/gauge/PQ/neutral-fermion/gravitational determinants and phases, finite matching data, and a controlled state/operator continuum limit. These are distinct obligations. The new negative results identify particular proposed repairs that cannot satisfy them; they are not impossibility theorems for every extension of S2.

## 6. Independent review and delivery

The [regulator review](INTERACTING_REGULATOR_CONSTRUCTION_2026-09-08_REVIEW.md) accepts the paired free BV construction and scalar counterterm, with 23 author and eight independent exact controls. The [selector-vacuum review](COUPLED_QUANTUM_VACUUM_2026-09-08_REVIEW.md) accepts the full massive insertion, harmonic projection and qualified stationarity test, with 36 author and twenty independent controls. The [coupled-Casimir review](COUPLED_SCALAR_CASIMIR_2026-09-08_REVIEW.md) accepts the exact sign theorem and finite-volume sum, with sixteen author and nine independent proper-time controls. The [UV review](UV_CONTINUUM_CONSTRUCTION_2026-09-08_REVIEW.md) accepts fixed-graph occupation-continuum evolution and the specified graph-limit obstruction after Hilbert-scale and convergence-proof clarifications, with 27 author and fifteen independent controls.

These 154 finite/exact controls check implementation and algebra. They do not replace the written continuum arguments or establish omitted quantum constructions. The actual frozen inputs, prior calculation files, historical audit records and earlier build records are preserved.

The current canon and working manuscript incorporate the reviewed scope in section 3.20, pages 53–57 of the 495-page PDF. [Validation](QUANTUM_CONSTRUCTION_VALIDATION_2026-09-08.json) records the independent evidence, history hashes, links and visual inspection; the [new build record](../paper/MONOLITH_QUANTUM_CONSTRUCTION_BUILD_2026-09-08.json) verifies the synchronized delivery mirror and unchanged prior overfull widths. No numbered gate or release is opened.
