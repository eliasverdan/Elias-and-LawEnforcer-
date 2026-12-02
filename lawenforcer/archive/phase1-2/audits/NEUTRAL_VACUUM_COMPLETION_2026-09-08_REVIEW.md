# Independent review of the conditional messenger Casimir completion

8 September 2026. Reviewer: charged-vacuum subtask. Reviewed [the note](NEUTRAL_VACUUM_COMPLETION_2026-09-08.md), its checker and result without changing the author's files.

**PASS within the stated conditional-factor and subtraction scope.** The complete integer graph image sum has coefficient -ell/(32 pi^(5/2)), and the independent Neumann endpoint half-trace has coefficient -1/(32 pi²). Both follow from the complex-field weight one. Removing only the simultaneous graph/base bulk zero image and the endpoint base zero image leaves precisely the author's two finite sums. The k=0,j!=0 and endpoint terms correctly fill the prior omission.

The Bessel kernels and their derivatives agree with direct differentiation. In particular d_mu I2=-4mu² K1(2mu d)/d and d_d I2=-4mu³ K3(2mu d)/d². The radius derivative includes the b^(3/2) prefactor/graph length and mu proportional to b^-1/2, while the Einstein periods are held fixed. The symmetric-period derivative is divided by three only after summing the cubic images; this is justified at equal periods.

The strict positive period derivative follows termwise from the proper-time integrand, including every nonzero base image. Therefore rho+p_i is negative for this factor. On a fixed flat constant-field background, a base-local covariant potential changes rho+p_i by zero, and curvature/derivative terms have vanishing first variation there. The author's restriction to a fixed state, fixed background and base-local EFT class is necessary and is stated. This is not a no-go for the other sectors balancing its stress or for an evolving metric.

Both shell bounds are conservative and valid: the four-dimensional count is 64n³+16n<=80n³, and the three-dimensional count is 24n²+2<=26n². The Gaussian upper bound on K2 is correctly derived by completing the square. The energy tail is expressly not used as a derivative tail or a rounding certificate.

Independent [review code](NEUTRAL_VACUUM_COMPLETION_2026-09-08_REVIEW_CHECKS.py) explicitly enumerates positive and negative graph winding and all ungrouped spatial lattice vectors, using SciPy Bessel functions rather than the author's grouped mpmath evaluator. [Four checks pass](NEUTRAL_VACUUM_COMPLETION_2026-09-08_REVIEW_RESULT.json): energy agrees within 3.3e-19, radius derivative from an independent symmetric difference agrees within 1.2e-11, the total period derivative agrees within 1.5e-13, and the residual-pressure sign is negative. This numerical review supplements rather than replaces the analytic convergence/sign proof.

No required repair was found. The conditional Q determinant must still be combined with its complementary Schur determinant exactly once; the author's note makes this restriction explicit.
