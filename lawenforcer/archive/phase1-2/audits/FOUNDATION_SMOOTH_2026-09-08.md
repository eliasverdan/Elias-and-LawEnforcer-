# Smooth classical evolution: ordinary solution families and a constructive tangent step

Date: 2026-09-08. Foundation step 7, continuing [the nonlinear pass](FOUNDATION_NONLINEAR_2026-09-08.md). All results concern the same selected leading two-derivative action S2. Higher-curvature terms retain their perturbative EFT status.

**The construction now has an infinite-dimensional family of ordinary smooth solutions with spatially varying colour fields and dynamical gravity, including nonanalytic data arbitrarily close to the stationary reference.** Its nonlinear initial constraints and every graph boundary condition are satisfied exactly. This settles a substantial smooth sector, while the unrestricted non-Abelian/sigma nonlinear theorem remains open.

There is also a constructive moving-form solver, with actual compatible Galerkin time jets and affine conormal forcing. It gives smooth time evolution in the augmented H1 form space. A separate joint spatial elliptic estimate and nonlinear bounds are still needed to promote it to the full smooth spacetime theorem.

The companion proofs are [smooth constrained solutions](FOUNDATION_SMOOTH_CONSTRAINTS_2026-09-08.md), [moving variational evolution](FOUNDATION_SMOOTH_BOUNDARY_2026-09-08.md), [metric/scalar coupling](FOUNDATION_SMOOTH_GRAVITY_2026-09-08.md), and [stationary tangent completion](FOUNDATION_SMOOTH_STATIONARY_2026-09-08.md). The [registration](FOUNDATION_SMOOTH_2026-09-08_REGISTRATION.md) fixes the scope.

The rebuilt working monolith has **468 pages**. This pass appears in section 3.11, pages 29–31; the [build record](../paper/MONOLITH_SMOOTH_BUILD_2026-09-08.json) pins the source/PDF and records rendered-page review. Earlier numbered gates, audit proofs and frozen deposits are retained.

## 1. A smooth ordinary family of the full selected action

Let f be a real source-free electromagnetic two-form on the original four-dimensional Lorentzian spacetime:

\[
 df=d{*f}=0.
 \tag{1}
\]

The two colour generators

\[
 T_1=\operatorname{diag}(1,1,-2)/\sqrt3,\qquad
 T_2=\operatorname{diag}(1,-1,0)
 \tag{2}
\]

are commuting, orthogonal, traceless and have equal trace norm squared two. Use the existing colour connection on both graph edges with Hermitian curvature

\[
 \mathcal F=T_1f+T_2*f .
 \tag{3}
\]

In Lorentz signature, * squared is minus one on two-forms. The squared invariant and Pontryagin form change sign under this duality, while the Maxwell stress is unchanged. Consequently

\[
 \operatorname{Tr}\mathcal F^2=0,\qquad
 \operatorname{Tr}(\mathcal F\wedge\mathcal F)=0,\qquad
 T_{\mu\nu}^{\rm colour}=4\kappa_c T_{\mu\nu}(f).
 \tag{4}
\]

Here kappa_c is the actual sum of the two colour kinetic coefficients and embedding indices already specified by S2. No new Maxwell field is added to the theory: f parametrizes two existing colour components.

Solve the ordinary Einstein–Maxwell equations with that positive stress coefficient,

\[
 M^2G_{\mu\nu}=4\kappa_cT_{\mu\nu}(f).
 \tag{5}
\]

Then retain b=1, c=c_star, the selected weak Wilson configuration, covariantly constant sigma, zero PQ connection, the exact sourced real messenger profile and zero fermions. Equation (4) removes the radion gauge force and the full colour-character PQ source. Its traceless stress also makes R=0, as required by the Jordan radius equation. Every other scalar/source equation is still the same stationary equation. The common colour connection has no internal curvature, so its endpoint conormals vanish and it lies in the diagonal sigma stabilizer.

The construction is globally valid on the original T3 slab in the zero-electric-period and zero-magnetic-period sector. Both f and *f are then exact spacetime forms, with global potentials. Their Cartan combination is a connection on the existing trivial SU(3) bundle. This does not require assigning an irrational nonzero integral flux to T1.

There is a useful correction to how this result must be interpreted. Equation (3) is imposed **after varying the original independent fields**. Substituting it into the action first would make its gauge kinetic scalar identically zero and incorrectly erase the stress, because the Hodge dual depends on the metric. This is an on-shell embedding of solutions, not a derived Maxwell action or a new independent field selection.

## 2. Nonanalytic initial data, constraints and a convergent approximation

Take a positive smooth pi-periodic amplitude a(z), for example

\[
 a(z)=1+\epsilon h(z),\qquad
 h(z)=e^{-1/\sin^2z}\ \text{when }\sin z\ne0,\quad
 h(z)=0\ \text{otherwise},\quad 0<\epsilon<1.
 \tag{6}
\]

This amplitude is smooth and nonanalytic. On the flat conformal torus choose

\[
 \bar E=a(x^3)(\cos x^3,\sin x^3,0),\quad \bar B=0,\quad
 \gamma=\psi^4\delta,\quad K_{ij}=(\tau/3)\gamma_{ij},\quad
 E=\psi^{-6}\bar E,\quad \tau\ne0 .
 \tag{7}
\]

The Maxwell divergence and both flux-period conditions hold exactly. The momentum constraint is zero. The remaining Hamiltonian constraint is the single nonlinear elliptic equation

\[
 -8\Delta\psi+\frac23\tau^2\psi^5
       -\frac{4\kappa_c}{M^2}a^2\psi^{-3}=0.
 \tag{8}
\]

Constant positive subsolutions and supersolutions bound psi. The derivative of its reaction term is strictly positive, so a monotone elliptic iteration converges to a unique positive smooth solution. Its linearization is invertible and gives smooth dependence on a. This is an actual nonlinear constraint solve, including its constant mode.

The smooth Einstein–Maxwell Cauchy theorem supplies a local development; the full-action embedding then verifies every graph and sourced-messenger condition for the entire solution. No analytic boundary identity theorem is needed. Uniqueness and dependence here are established within the embedded sector; they are not silently promoted to every unrestricted graph solution.

These nonanalytic data can approach the original stationary reference. Set a_delta=delta(1+delta h) and tau_delta=delta sqrt(6 kappa_c/M²). The elliptic barriers give psi_delta tending to one, and its equation gives convergence in every smooth norm. The colour fields and extrinsic curvature tend to zero. The homogeneous extrinsic-curvature contribution balances the positive gauge energy at quadratic order; the stationary linear constraint cokernel is not being discarded.

For a fixed amplitude, approximate it by positive pi-periodic Fourier polynomials and solve (8) at each step. Every approximant satisfies the exact nonlinear Einstein/Maxwell constraints, the fixed bundle conditions and all graph corners. Smooth Cauchy estimates give a common shorter lifespan and convergence of these full-action solutions. The common time comes from smooth Einstein–Maxwell estimates, not an assumed uniform analyticity radius.

## 3. A boundary-compatible moving-form construction

Fix the actual local augmented Coulomb form space V inside its weighted Hilbert space H. It retains the independent sigma coordinate and the joint normal relation

\[
 P_{\rm allow}(n\rho a_r+C_0^*\chi)=0 .
 \tag{9}
\]

The natural conormal operator domain moves with the body. Reference spectral subspaces need only approximate V; they generally fail the moving Robin operator conditions. The new construction respects this distinction.

After complementary Gauss elimination, the linear variational equation has a positive H-bounded mass M(t), a symmetric Garding-coercive stiffness K(t):V to V*, a skew gyroscopic map D(t):V to H, and bounded lower terms:

\[
 M u_{tt}+(M_t+D+B)u_t+K u+T u=F.
 \tag{10}
\]

Here T may map V to H without symmetry. All coefficients are smooth in the displayed operator spaces. The finite residual Gauss equations and the actual source Ward identities remain part of its physical application.

The proof now constructs solutions. At time order k, the apparently rough term from differentiating K is cancelled by adding the cross energies

\[
 \sum_{j=1}^k {k\choose j}
       a^{(j)}(u^{(k-j)},u^{(k)})
 \tag{11}
\]

to the usual energy. Weighted lower energies make the result coercive. Fixed form-spectral Galerkin equations then have uniform estimates at every time order; a weak limit and the one-higher derivative bounds give an actual solution smooth in time with values in V.

Affine conormal forces are V* functionals. For a shifted coercive form, the joint lift ell=(K+lambda I)^(-1)r turns a residual r into an H-valued force after retaining all its time derivatives. For general compatible initial data, a V-valued Borel curve matches the entire specified time-jet list. Its residual is flat; the same lift reduces it to a zero-initial-jet Galerkin problem. This removes the earlier need to pretend that a finite projection preserves every moving boundary corner.

Continuity follows from direct finite-seminorm energy estimates, not from an assumed continuous Borel extension. The proof is a smooth-in-time variational theorem. It does not by itself identify the solution with a fully smooth spatial graph field, or provide the tame bounds needed to iterate the nonlinear equations.

## 4. Freely varying geometry does not create an extra conormal source

Use the physical normal currents

\[
 p_\mu=(g_5^2\lambda_e b)^{-1}F_{r\mu},\qquad
 S=(\lambda_e b)^{-1}D_rQ.
 \tag{12}
\]

The lower-index physical endpoint equations are epsilon p_mu equal to the negative sigma current, and epsilon S equal to the fixed messenger source. After the relative sigma-frame transport, their tangent rows have no independent delta-b or delta-g source. The radius dependence is already included in delta p and delta S. In Einstein variables the gauge and sigma fluxes share the same b^(-1) weight and cancel. The messenger flux carries b^(-2) and vanishes by its own tangent source row.

The metric and scalar coupling also has a useful form structure. A rough graph force generated by a base metric/scalar position z pairs as B(z,q), bounded by C||z||H_base ||q||V_graph. Its adjoint maps graph V into base H. Add this pair to an auxiliary symmetric stiffness; the difference from the actual harmonic Einstein source is a permitted lower V-to-H term in (10). An H shift restores coercivity. This uses a positive auxiliary harmonic-wave energy and the physical matter/scalar energies; it does not assert a positive gravitational action Hessian.

These are concrete interfaces between the moving-form theorem and the coupled tangent equations. The remaining spatial mapping problem includes the Robin Green terms produced by eliminating Gauss. They cannot be replaced by an interior Fourier multiplier merely because its interior symbol has order zero.

## 5. Stationary-body smooth finite-Grassmann completion

At the exact stationary body the missing spatial upgrade is already available from the actual fixed graph operators. The completed stationary gauge blocks, full radion/messenger form, coefficient and Wilson Hessians, and harmonic Einstein wave equation form one forced tangent system. The total integrated potential has zero value and first variation, so the linear metric equation decouples from unknown bosonic perturbations at that body.

The spectral wave formula includes the continuous zero-eigenvalue limit; it does not invert physical massless modes. Smooth initial corners, smooth affine lifts and time differentiation give every time derivative. The fixed spatial elliptic equations then recover all internal and base derivatives. Full gauge and diffeomorphism source identities propagate the constraints.

Thus the named bosonic tangent hypothesis BT is supplied **at the stationary reference**. Combined with the existing forced Dirac theorem, this yields smooth S2 evolution for any fixed finite Grassmann algebra with that body and complete compatible initial superconstraints/corners. The ordinary body remains stationary; the positive-degree coefficients may vary freely as permitted by their equations and constraints.

The nine generic Gauss kernel conditions and four flat-torus gravitational mean conditions still restrict the initial data. Arbitrary odd initial coefficients are not automatically admissible.

## 6. The remaining main requirement

The general smooth proof now has two sharply defined remaining stages:

1. Prove the joint augmented spatial elliptic estimate for the moving reduced operator, including pressure/Gauss reconstruction, natural affine rows, coefficient derivatives and the precise bulk/boundary Sobolev spaces. This upgrades the constructed time-smooth form solution to the full moving-body BT required by the fermion induction.
2. Prove uniform nonlinear estimates and convergence for a common compatible approximation in those spaces, retaining the full initial Einstein/Gauss constraints and their source identities.

The unrestricted theorem cannot be inferred from the new invariant solution sector or from the moving-form theorem alone. In particular the latter's high-order constants involve progressively higher body derivatives. A contraction or Nash–Moser construction must quantify that dependence.

The [51-check suite](FOUNDATION_SMOOTH_2026-09-08_CHECKS.py) and [result](FOUNDATION_SMOOTH_2026-09-08_RESULT.json) verify finite duality, Cartan, current, conformal and residual-lift identities. They are separate from the written PDE proofs. The [validation manifest](FOUNDATION_SMOOTH_2026-09-08_VALIDATION.json) records artifact checks and independent reviews. No new measured prediction, quantum completion, total PQ quality bound or derivation of the action from metric geometry is claimed.
