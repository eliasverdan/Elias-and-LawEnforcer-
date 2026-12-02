# Common-origin construction: analytic and numerical validation plan

9 September 2026. Written before new integrations or finite matrix evaluations for this successor. This is a construction and identity test, not a search over vacuum parameters. Earlier protected-junction and gauge-contrast files are preserved. No numbered gate is opened.

## Scientific target

Construct one local parent supplying both the gauge metric and fermion matching/response. Test whether that construction excludes the symmetric-vacuum mechanism. Distinguish a derived relation among induced operators from a claim about the full renormalized action.

The primary candidate is a minimally coupled five-dimensional common-trace gauge/Dirac action on a connected conformally flat interval, with smooth positive conformal factor a(z), three copies of R=(4,4), and a real parent/family-scalar mass. The original short-far Gs and long-far G reductions and mixed fermion projectors remain at the physical endpoints. The old junction becomes an artificial cut with smooth fermion matching, not an independent boundary kinetic/bridge action. Resolved finite endpoint collars have the same local fields and are eliminated exactly when describing their core response. No independent microscopic kinetic actions are added at the physical endpoints. This last absence is an explicit minimal matching assumption, not a boundary Ward identity.

For a smooth metric, rescaling chi=a^2 Psi gives the canonical Dirac operator with mass M(z)=a(z)m(z); the gauge density is a(z)/g5^2. Piecewise-constant coefficients in the numerical checks are exact variational weighted-interval models and transparent Dirac interfaces, or transfer approximations to smooth profiles. No discontinuous metric is asserted to solve a gravitational field equation.

The secondary candidate is local heavy vectorlike matter. Derive its exact Schur kernel, determinant cap, leading low-energy coefficients and location of the gauge threshold. Do not replace a four-dimensional boundary threshold by a bulk density or count the same determinant twice.

## Frozen finite controls

1. Symbolically verify the conformal Dirac rescaling, the determinant of a general two-by-two transparent Dirac endpoint matching matrix, the transfer determinant-one identity and the exact finite-collar response expansion. The physical mixed endpoint determinant is to be derived before using any old limiting formula.
2. For segment profiles specified by (length, common gauge density, scalar Dirac mass), evaluate the following five cases: [(1.25,1,0)]; [(.25,4,0),(1,1,0)]; [(.25,256,0),(1,1,0)]; [(.2,.5,-3),(.3,4,2),(.75,1,-.5)]; [(.1,3,5),(.15,.2,-4),(.4,2,1),(.6,.7,-2)]. The mass is the canonical real scalar mass. The last two profiles test noncommuting ordered transfers, not chosen vacuum angles.
3. At p=.07,.7,2.3 and theta=.4,1.1,2.5 compare the complete 33-by-33 physical-end gauge matrix with the reduced three-factor expression. Compare a separate first-order fermion matching matrix including all segment interface constraints with the endpoint transfer determinant. Confirm positive Euclidean transfers and that the reversed multiplication order is not silently used.
4. Independently solve the ordered transfer ODE for one smooth profile on [0,1.25]: a(z)=1+.3 sin(2 pi z/1.25), M(z)=2 cos(pi z/1.25). Check positive off-diagonal transfer entries, determinant one and agreement with a converged piecewise-constant approximation at p=.7. This is a transcription/convergence control, not evidence that this metric solves the coupled field equations.
5. For massless constant unit density and total length T=1.25, check the exact gauge factors, exact fermion ratio 1+x csch^2(pT), endpoint energy, and endpoint angular curvature against adaptive momentum integration and independent zeta constants. Evaluate x=0,.25,.5,.75,1 at orders 64 and 128, with no parameter fitting. Keep any infrared logarithm of the endpoint fourth derivative separate from the finite second theta derivative.
6. Check the massive localized-mediator Schur identity and the relation |lambda_ind(p)|^2=M^2 k_s_ind(p) k_l_ind(p), retaining the determinant of the eliminated heavy block. Verify the allowed variation of mixing strength at fixed mediator mass/representation. This matching control does not claim an induced bulk gauge coefficient or a vacuum of an enlarged theory.

## Controls and reporting

Use the existing scientific runtime without changing it. Relative matrix comparisons must agree to 1e-8; integral and finite-curvature comparisons to 1e-8. Report actual discrepancies. Write input and source SHA256 hashes, preserve preceding files, and register any necessary substantive extension separately before evaluating it. Algebraic sign and scope proofs supply the continuous conclusions; finite checks do not substitute for those proofs. Report a negative construction result directly if the derived full operator retains the symmetric minimum.
