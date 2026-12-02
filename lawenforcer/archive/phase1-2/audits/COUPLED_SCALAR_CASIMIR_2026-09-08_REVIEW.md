# Independent review of the coupled scalar Casimir and Schur-factor sign

8 September 2026. Reviewed [the full note](COUPLED_SCALAR_CASIMIR_2026-09-08.md), exact secular function, summation checker and result. Previous inputs and artifacts are unchanged.

**Verdict: accepted within the stated Gaussian and finite-volume scope.** The actual real-Q/radion Hessian has the claimed finite spatial stress, and its complementary Schur factor cannot cancel the conditional real-Q pressure. The separately appended imaginary-Q factor remains conditional on the PQ fields; the note does not claim their mixed determinant is solved.

## Variational and sign proof

The positive mass form supplies the physical Hilbert norm, and the stiffness is interpreted as the H_N quadratic form on q-beta w in H1. Restricting beta=0 is a closed codimension-one form restriction and gives exactly the real-Q Neumann problem. The min--max inequalities lambda_n<=nu_n<=lambda_(n+1) therefore hold without requiring the sourced w itself to satisfy homogeneous Neumann operator rows.

Summing exponentials yields the lower heat-trace bound term by term. For the upper bound, exp(-s nu_n)>=exp(-s lambda_(n+1)); after truncation the resulting telescope is exp(-s lambda_0) minus a nonnegative final term. The compact spectral growth permits the limit. The strict lambda_0<nu_0 at this benchmark gives strict positivity of T_c-T_N for every s>0. Although the complementary spectral measure is a difference, its Laplace transform is positive, which is the property needed for the proper-time stress proof.

The real-boson prefactor in equation (3) is correct. The nonzero spatial image factor suppresses s near zero, and the positive mass gap suppresses infinity. Differentiating a period inserts -P_i j_i^2/(2s), which reverses the negative prefactor. Thus V_fv<0, partial_(P_i)V_fv>0 and rho+p_i<0 hold for the whole coupled block and its complementary factor. A base-local covariant counterterm at this same flat constant background has no period-dependent rho+p_i and cannot change this result. This does not exclude compensation by a different determinant, state or geometry.

## Independent summation and tails

I independently reproduced both the combined two-factor and complementary-factor energies and summed period derivatives using the proper-time integral of a Poisson-dual one-dimensional theta series. This does not import the author's Bessel sum, integer-image degeneracies or shell implementation. The four values agree with the author's result well within 2e-18. Nine independent numerical/algebra controls pass in [the review checker](COUPLED_SCALAR_CASIMIR_2026-09-08_REVIEW_CHECKS.py) and [result](COUPLED_SCALAR_CASIMIR_2026-09-08_REVIEW_RESULT.json). The comparison uses the author's supplied high-precision root approximations, so it is an independent image/integration check rather than an independent directed root certificate.

I also checked the analytic truncation arguments. The Bessel bound follows by completing the Gaussian square after cosh u>=1+u^2/2. Spatial shells have 24n^2+2 points. For energy, the remaining power is n^(-1/2), bounded by one; for the period derivative it is n^(1/2), bounded by n. These yield the two stated image geometric series. Monotonicity of the exact positive kernels in mass permits all retained-mode tails to be bounded by the lightest kernel before applying this estimate.

For omitted mixed eigenvalues interlacing gives mass >=pi(n-1)/L. In the registered L=1 units, substituting the lower masses into the decreasing kernels yields n^(3/2) and n^(5/2); bounding these by n^2 and n^3 gives precisely the differentiated geometric series in graph_tail(). The first omitted mixed index seven maps to n0=6, while the first omitted conditional Neumann index maps to n0=7. The different starting values are necessary and are correctly used. The small quoted truncation bounds exclude root, Bessel and floating arithmetic errors; they do not certify every printed decimal.

## Scope retained

The subtraction removes the entire infinite-base determinant at the same background. The result fixes a finite-volume difference and stress, not the infinite-base absolute potential or an off-reference radius tadpole. The determinant identity permits replacement of the conditional real-Q factor by the full real-Q/radion block, without adding a second messenger. Imaginary-Q/PQ mixing, metric/fermion/gauge sectors and finite matching remain necessary for an actual coupled vacuum. The derived opposite-pressure requirement is a target for those missing terms, not a fitted or established physical vacuum.

No mathematical repair to the author's sign theorem, normalization or numerical values was required during this review.
