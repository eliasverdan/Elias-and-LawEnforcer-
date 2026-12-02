# One operator, units and matching convention for the new calculations

7 September 2026. Adopted working convention for the five-task construction pass. This fixes notation and executable interfaces; it does not claim that the parent metric bundle selects the successor Card, Euclidean realization or matching coefficients.

## 1. Dimensions and scales

Use hbar=c=1 and the reduced Planck mass. Physical Lorentzian signature is (-,+,+,+). The Riemann convention gives positive scalar curvature to the round Euclidean sphere. Write

S_L = integral sqrt(-g) [F(phi) R/2 - K_ab(phi) partial phi^a partial phi^b/2 - V(phi) - H_AB(phi) F^A F^B/4 + ...].

The corresponding Euclidean terms are -F R_E/2, +K (partial phi)^2/2, +V and +H F_E^2/4. Thus a negative Euclidean Dirac a2 coefficient has the sign required for a positive Lorentzian Einstein coefficient; no sign is changed independently in an observable.

| Quantity | Definition | Mass dimension |
|---|---|---|
| L | physical long-edge length, still unselected | -1 |
| q | L times Euclidean momentum magnitude | 0 |
| mu_star | 1/L, common matching scale | 1 |
| ell_w | physical short-edge length | -1 |
| W | pi L/(2 ell_w) | 0 |
| s | W0/W, W0=2 pi | 0 |
| c_e | M_e ell_e, serialized bulk mass | 0 |
| k_e | ell_e/g_(e5)^2, serialized bulk gauge coefficient | 0 |
| K_boundary | physical boundary kinetic length/L | 0 |
| theta | long-edge vector-cocharacter Wilson angle | 0 |
| Phi | Hermitian scalar endomorphism in the elliptic reference Dirac operator | 1 |
| Lambda | physical spectral cutoff scale | 1 |
| ell_F | physical length multiplying the printed variation metric | -1 |
| F and K_theta | Einstein coefficient and Wilson-angle kinetic coefficient | 2 |
| rho_vac and V | energy densities | 4 |
| Lambda_Einstein | rho_vac/M_Pl^2 at a constant vacuum | 2 |

The supplied Card has L=1, ell_w/L=1/4 and synthetic dimensionless coefficients. This does not set L in GeV inverse. A common rescaling L->aL, all edge lengths->a times their former values, M_e->M_e/a and g5^2->a g5^2 preserves the dimensionless response problem. It changes masses by 1/a and energy densities by 1/a^4. Consequently the Card alone cannot select an absolute mass scale.

## 2. Frame, domain and multiplicity interfaces

Use the exact standard-trace sidecar `GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json` for the successor calculation: Hermitian SU(n) generators have inner product 2 tr_fund(AB); the Spin(5) anti-Hermitian frame uses -tr_vector(AB) and its declared unit-Gram conversion. The hypercharge column is pulled through the complete kinetic form. No separate weak-angle normalization is chosen.

For example, if p_Y is the common hypercharge connection column and H is the complete kinetic matrix, 1/g_Y^2=p_Y^T H p_Y. Under a simultaneous basis/coordinate change this contraction is invariant. A change of invariant form without the inverse coefficient transformation changes the model.

Use the lepton v2 sign module explicitly. In the charged L/R frame a right-handed kinetic response carries the same negative sign as its Wentzell term; in the neutral all-left Nambu frame the conjugated kinetic responses are positive. The actual functions, projectors, Card and domains remain those identified in the proof artifacts. Frame changes do not amount to independent choices of boundary conditions.

Define R_N=log|det X24(theta)|-log|det X24(0)| and R_e analogously for the charged matching matrix at fixed q, Card, chart and W. Theta-independent invertible row/column transformations preserve these relative magnitudes exactly. They do not determine a Pfaffian phase or justify doubling a Real fermion. Physical sector multiplicities must be inherited from the action/measure; no extra factor two is inferred from a Nambu display.

With U(theta) the dimensionless integrated, correctly weighted relative functional, V_rel=L^-4 U. Write the scalar kinetic term as (zeta(theta)/(2L^2))(partial theta)^2. At a stationary point and at leading derivative order,

m_curvature^2 = L^-2 U''(theta_star)/zeta(theta_star).

This is a curvature mass in that approximation. The physical pole requires the full two-point function and residue. When U starts at one loop, inserting a one-loop zeta correction without the two-loop potential is only a partial next-order calculation.

## 3. Printed fibre metric versus generator spectrum

Use G_q(h,k)=tr(q^-1 h q^-1 k)+lambda tr(q^-1 h)tr(q^-1 k), with h an actual metric variation. The orbit derivative is h=2qS. Thus G_variation=4 G_generator; at n=4 its scalar is -9. In a fixed product physical metric g_X+ell_F^2 G_variation the internal scalar is -9/ell_F^2.

For the same geometrically scaled Laplace/Dirac-square problem, eigenvalues in generator units convert as

lambda_phys = lambda_generator/(4 ell_F^2),
lambda_in_L_units = (L/(2 ell_F))^2 lambda_generator.

This formula transports a specified scaled operator. It does not identify the indefinite physical fibre with an elliptic benchmark, convert unrelated endomorphism terms, or set ell_F=L. Those bridges need matching data.

## 4. Heat convention and explicit Euclidean reference operator

For a stated positive self-adjoint elliptic operator P, write

Tr exp(-tP) ~ sum_n a_(2n)(P) t^(n-d/2),
f_k = integral_0^infinity u^(k-1) f(u) du,
fhat_k = f_k/Gamma(k), k>0.

In d=14 the first weights are fhat7 Lambda14, fhat6 Lambda12, fhat5 Lambda10; a_(2n) includes (4pi)^-7. The raw adjacent ratio f6/f5 is five times fhat6/fhat5. These follow from the Mellin/heat identity; see [Vassilevich, equations 2.24 and 4.26-4.28](https://arxiv.org/pdf/hep-th/0306138).

For the explicit scalar/gravity computation choose a Riemannian spin product X_E^4 times F_E^10 with specified self-adjoint domain and trace, and a unitary rank-r coefficient bundle. This is a conditional Euclidean reference, not a construction of the parent's missing positive operator. Use Hermitian gamma matrices, anti-Hermitian connection A, Hermitian Phi, chirality gamma_*, and

D_Phi = i gamma^A nabla_A + gamma_* Phi,
P = D_Phi^2 = -(nabla^2+E),
E = -R_Y/4 - Phi^2 + gamma^(AB) F_AB/2 - i gamma^A gamma_* D_A Phi.

For bulk integrated coefficients assume no boundary, or explicitly keep the missing boundary coefficients. The gauge curvature here is the coefficient-bundle curvature, not a tangent-frame connection masquerading as an independent gauge field. The resulting calculation is in `REDUCED_SCALAR_GRAVITY_ACTION_2026-09-07.md`.

## 5. Matching conditions are declared together

At a selected vacuum phi_star require F(phi_star)=M_Pl^2>0, a positive scalar kinetic matrix on physical directions and positive gauge kinetic form. Match the finite cosmological coefficient, curvature-squared coefficients and scalar couplings at mu_star, with the same scheme and reference for all sectors. Their values are not fixed by this convention document.

The graph relative functional supplies angle-dependent differences only. It cannot determine an absolute vacuum constant, a gravitational coefficient or a global determinant phase that its subtraction removes. Two actions differing by a fixed integral sqrt(-g) c_R R^2 give the same flat Card response data. This explicit freedom proves that the current response Card cannot uniquely determine the complete scalar/gravity action.

The convention closes the dimensional/sign/normalization interface for new computations. Physical matching and the positive parent realization remain separate construction tasks; none is declared proved merely because its symbol is now unambiguous.
