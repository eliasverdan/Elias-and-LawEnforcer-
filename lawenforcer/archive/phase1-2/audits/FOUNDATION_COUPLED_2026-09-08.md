# Coupled continuation: boundary estimates, spinor variables and exact backreaction

Date: 2026-09-08. Foundation step 5, following [spatial evolution](FOUNDATION_EVOLUTION_2026-09-07.md).

**Main result.** The selected common action admits an explicit family of smooth classical solutions with nonzero fermionic, gauge and gravitational backreaction in a two-generator Grassmann algebra. These solutions retain the continuum graph and its physical endpoint conditions. The sources are nilpotent classical bilinears, not real quantum expectation values. This is a useful existence result within the selected stationary branch; it does not establish nonlinear evolution for arbitrary real bosonic backgrounds.

The general problem advances in two further ways. An adapted connection cancels the highest gauge/sigma boundary flux in a joint a priori estimate. The selected gravitational coupling and an exact Einstein-frame spinor rescaling remove apparent bulk second-derivative losses. Neither calculation eliminates the remaining need for a convergent coupled boundary iteration.

The [registration](FOUNDATION_COUPLED_2026-09-08_REGISTRATION.md), [boundary proof](FOUNDATION_COUPLED_BOUNDARY_2026-09-08.md), [spin/gravity proof](FOUNDATION_COUPLED_SPIN_GRAVITY_2026-09-08.md), and [constraint construction](FOUNDATION_COUPLED_CONSTRAINTS_2026-09-08.md) specify the hypotheses and derivations. Historical audit files are unchanged.

## 1. One action and one reference

Continue the carrier-only physical selection of the action pass. There is no new transverse spinor module, elementary Higgs, gauge species or independent endpoint fermion. The full graph, faithful endpoint reductions, independent junction sigma, coefficient fields, relative PQ sector and symmetrized fermion terms belong to the same action. The reduced gravitational term is M²b R_J/2, with g_E=b g_J, b>0 and the previously supplied potentials and matching constants. Edge lengths are ell_e=L_e b, with fixed reference L_e. Boundary kinetic matrices remain positive K=L0 exp H(c).

The explicit coupled family is based at the selected stationary solution on R times flat T3, with periodic spin structure, b=1, c at its selected target, flat graph connections with the selected Wilson invariant, covariantly constant sigma, the actual nonconstant sourced real messenger profile, and zero odd field. Total Einstein-frame potential and its first variation vanish there. The chosen positive radion, selector, Wilson and sourced-messenger blocks are the same supplied blocks used in step 4.

All statements require fixed positive lengths, the actual complete charged/Real carriers, compatible bundle presentations and smooth data. A general prescribed-background spinor theorem retains the timelike-coordinate hypothesis of step 4 where its Hamiltonian graph estimate is used. No limiting statement at b=0 or a change of kinetic rank follows.

## 2. The joint gauge/sigma estimate

Ordinary differentiation of the moving sigma current map produces a coefficient derivative multiplying the highest electric trace. The physical solution energy does not control that trace separately. The repair is a connection adapted to the independent sigma field.

Write the junction sigma locally as U in K_s times K_l modulo H, with the reductive splitting k=h plus m and dim m=18. Let

\[
 \omega_\mu=U^{-1}(\partial_\mu+A_\mu)U,\qquad
 a_\mu=P_h\omega_\mu,\qquad\eta_\mu=P_m\omega_\mu,
 \qquad\zeta_\mu=\operatorname{Ad}_U\eta_\mu .
 \tag{1}
\]

The fixed positive H-invariant sigma metric is denoted by B. The adapted adjoint derivative is hat D=D_A-ad zeta. In the U frame it is exactly d+ad a, and therefore

\[
 \widehat D_\mu(\operatorname{Ad}_U Bv)
       =\operatorname{Ad}_U B\nabla^h_\mu v .
 \tag{2}
\]

This is parallelism of the actual current map. The canonical H connection generally differs from the Levi-Civita connection of B; its algebraic torsion and metric difference are retained in the sigma equation.

Use the weighted conormal p_mu=(g5² ell)^(-1)F_rmu. Its endpoint relation is epsilon p_mu=-Ad_U B eta_mu, including the temporal charge condition. Commuting with (2) makes the highest bulk electric work exactly cancel the differentiated sigma electric work. Extend zeta into fixed disjoint collars by normal gauge parallel transport. The gauged Maurer-Cartan identity gives, at the junction,

\[
 \widehat F^U_{\mu\nu}
       =P_hF^U_{\mu\nu}-P_h[\eta_\mu,\eta_\nu].
 \tag{3}
\]

At order m this curvature is differentiated at most m-1 times. Thus the time-dependent connection requires a lower electric trace, not the uncontrolled top trace. Gauss recovers the normal electric derivative; Bianchi recovers the normal derivative of tangential magnetic curvature; the evolution equations recover the other normal derivatives. Ignoring Gauss would leave a zero-speed normal component uncontrolled.

For m>=5, already smooth constrained solutions on a positive patch consequently obey a joint same-order polynomial energy bound. The relative PQ boundary source is retained, and its positive-order flux vanishes in its fixed source trivialization. The mixed PQ-colour currents are products of first-order curvatures and are controlled at this higher regularity. Prescribed g,b require their stated geometric derivative bounds.

**What remains.** A difference between two ordinary Picard iterates leaves a term of the form

\[
 -\langle(\delta C)^*\eta^{old},\gamma\delta E\rangle ,
 \tag{4}
\]

where C is the moving current map. The single-solution cancellation does not cancel (4) between different adapted connections. A transported difference variable, compatible gauge reconstruction and a constraint-preserving approximation are still needed. The new result is an a priori estimate for smooth solutions, not a general nonlinear existence theorem.

## 3. Spinor/gravity derivatives: two exact simplifications and a boundary obligation

For the matter metric G5=g_J+ell²dr², ell=L_e b, warped curvature gives

\[
 \operatorname{Ric}^{(5)}_{\mu\nu}
   =\operatorname{Ric}^J_{\mu\nu}-b^{-1}\nabla_\mu\nabla_\nu b .
 \tag{5}
\]

With T the total Jordan matter stress including the selected potential, the Einstein equation is equivalently

\[
 \operatorname{Ric}^J_{\mu\nu}
 =\frac{T_{\mu\nu}-g^J_{\mu\nu}T/2}{M^2b}
       +b^{-1}\nabla_\mu\nabla_\nu b
       +\frac{g^J_{\mu\nu}}{2b}\Box_Jb .
 \tag{6}
\]

Hence the Hessian cancels in (5). If J_b denotes the graph force in the b variation, the trace and radius equations give

\[
 3M^2\Box_Jb=T+2b(V_{J,b}-J_b).
 \tag{7}
\]

The Ricci term in the differentiated bulk Dirac equation can therefore be expressed using first-order matter variables and forces. The cancellation uses F'/F=1/b for F=M²b. It is a structural property of this supplied action, not a proof that geometry uniquely selects F.

The same shortcut cannot be applied blindly at an endpoint. The boundary Weyl operator sees Ricci_J itself and retains its Hessian of b in Jordan variables. The exact Einstein-frame normalization provides a better common presentation:

\[
 \chi=b^{-1/4}\Psi_J,\qquad
 \left[i\Gamma_E^\mu\nabla^E_\mu
       +iL_e^{-1}b^{-3/2}\Gamma^rD_r
       -b^{-1/2}\mathcal M\right]\chi=0 .
 \tag{8}
\]

The base bulk kinetic density is now the fixed L_e; no derivative of b remains in (8). With z=X gamma chi, the endpoint coefficients are

\[
 K_E=b^{-1}K,\qquad B_E=b^{-3/2}B_F,\qquad
 y_E=b^{-3/2}Y\gamma\chi .
 \tag{9}
\]

The endpoint equation is the same symmetrized Weyl equation with these coefficients. Base spinor jets now commute against Ricci_E, which the Einstein equations express algebraically in stress. Normal derivatives are reconstructed from (8). The metric connection associated with K_E has curvature involving first scalar derivatives and gauge curvature; commuting it does not add an independent scalar Hessian.

There is still a genuine coupled trace constraint. If Z_mu=nabla^E_mu chi and xi_mu is the endpoint jet formed with the K_E-compatible connection, then

\[
 \xi_\mu=X\gamma Z_\mu
       +\frac12K_E^{-1}(D_\mu K_E)z+(D_\mu X)\gamma\chi ,
 \tag{10}
\]

with the actual source-map connection retained; the last term vanishes only in a genuine parallel source chart. Its right side contains dynamical scalar and source-map gradients. Copying the original Dirac domain independently for every jet would be wrong. The coupled affine domain, the scalar equations and the fermionic stress must enter a common estimate and iteration.

Equations (5)–(10) concern the metric used by the reduced matter action. They do not impose five-dimensional Einstein equations or cure the previously proved mixed-stress obstruction to an unrestricted higher-dimensional truncation.

## 4. Forced stationary equations and compact constraints

At the stationary body, a known affine fermion trace defect h can be lifted in the augmented equation/boundary space. Subtracting a lift ell_h reduces the problem to the fixed homogeneous domain:

\[
 \dot z=A_0z+F+A_{\max}\ell_h-\dot\ell_h .
 \tag{11}
\]

The endpoint natural forcing is included in F with its actual kinetic inverse. The stationary unitary propagator solves this forced problem. Smoothness requires the full equation-generated initial corner hierarchy; recursive differentiation and the invertible normal Dirac coefficient then recover smooth base and internal derivatives. This is a smooth forcing theorem and does not assert a loss-free estimate for arbitrary rough trace data.

For a finite Grassmann algebra, new even and odd degrees solve the stationary body-linearized even or odd equations with known lower-degree forcing. The forced blocks are now supplied, but compact initial constraints still restrict the data.

On flat T3 write the linearized gravitational constraint maps as

\[
 L_Hh=\partial_i\partial_jh_{ij}-\Delta\operatorname{tr}h,\qquad
 (L_M\kappa)_i=\partial_j\kappa_{ij}-\partial_i\operatorname{tr}\kappa .
 \tag{12}
\]

For zero-mean f,s their right inverses include

\[
 h_{ij}=\delta_{ij}(-2\Delta)^{-1}f,\quad
 W=\Delta^{-1}s,\quad
 \kappa_{ij}=\partial_iW_j+\partial_jW_i
                    -\tfrac12\delta_{ij}\operatorname{div}W .
 \tag{13}
\]

At nonzero base momentum xi, the actual augmented gauge form is generated by R_xi epsilon=(i xi epsilon,d epsilon), so R_xi^*R_xi=|xi|²+d^*d is coercive. Endpoint charges are functionals in the form dual, not fictitious square-integrable bulk sources. At xi=0 the source must annihilate the unbroken kernel. The relative PQ Dirichlet ghost block has its own positive form.

These give constructive range tests and inverses, not permission to choose arbitrary nonzero total colour charge or average gravitational source on a compact slice. Ward identities propagate constraints that have been solved; they do not remove their initial cokernel.

## 5. An exact two-mode coupled solution

Choose an actual strictly positive KK mass mu of a complete charged Dirac sector without a Majorana bilinear, and two different allowed base momenta k,l. Use positive-energy modes of that same internal mass:

\[
 E_p=\sqrt{\mu^2+|p|^2},\quad
 \Omega=E_l-E_k,\quad \xi=l-k.
 \tag{14}
\]

Because mu>0, the massive dispersion relation has gradient norm strictly below one, and

\[
 |\Omega|<|\xi|,\qquad
 \delta=|\xi|^2-\Omega^2>0 .
 \tag{15}
\]

Let theta1,theta2 be real odd generators and put zeta=i theta1 theta2. With the actual adjoint convention, the fermion bilinears are zeta times the cross-mode source and its conjugate. They have only nonzero Fourier momenta plus/minus xi and frequencies plus/minus Omega. Thus every compact zero-mode constraint projection vanishes. The local source need not vanish.

The stationary physical bosonic operators have nonnegative internal blocks. At this source frequency their spatial blocks satisfy

\[
 A_\xi-\Omega^2\ \geq\ \delta I>0 .
 \tag{16}
\]

Their variational resolvents, including smooth affine endpoint lifts, provide the unique response at these frequencies. At the stationary body the first variation of the integrated bosonic stress vanishes: total potential, its first variation, all base derivatives and field strengths vanish. The degree-two harmonic Einstein equation is therefore driven by the fermion stress alone. Its response divides by M²delta/2. The full fermion Noether identity includes endpoint contributions and makes this stress conserved. Gauge Ward identities similarly include the sigma and coefficient torques. The subsidiary equations at the same spacelike frequency have no kernel, so the response satisfies the physical gauge and Einstein constraints.

If u_k,v_l are the two homogeneous fermion modes and Z2 the resulting bosonic response, then

\[
 \Psi=\theta_1u_k+\theta_2v_l,\qquad
 Z=Z_0+\zeta Z_2
 \tag{17}
\]

solves the full selected classical equations and natural boundary conditions. Indeed zeta²=0 and zeta Psi=0. There are no uncomputed higher degrees: every nonlinear correction beyond the solved degree-two equations vanishes identically. Restricting this smooth solution to a time slice supplies compatible initial data and every corner jet.

For a transparent example take k=0, l nonzero. Then delta=2mu(sqrt(mu²+|l|²)-mu)>0. The rational diagnostic mu=3, |l|=4 gives Omega=2 and delta=12; these are illustrative units, not predicted graph masses. For aligned spin polarization, the rest and moving Dirac eigenvectors have nonzero charge-density interference, so (17) can have nonzero local gauge and gravitational response. It is not a backreaction-free formal fermion solution.

This establishes a nonempty fully coupled classical Grassmann sector around the selected reference. It is not an ordinary positive-density matter solution, a quantum state, a general commuting-spinor theorem or a nonlinear theorem for arbitrary real bosonic bodies. Higher finite-Grassmann constructions retain their complete range and compatibility conditions.

## 6. Continuum response and the remaining proof order

A weak covariant symplectic form need not be inverted on every Sobolev dual in order to define a response to smooth variational sources. Around a finite-Grassmann solution with the stationary body, after the actual affine boundary lifts, write the combined Jacobi/equation-boundary operator as P=P0+N, where N raises degree. For the established smooth forced source class the retarded inverse is a finite sum,

\[
 G^R=G_0^R\sum_{j=0}^{J}(-NG_0^R)^j ,
 \tag{18}
\]

and likewise for the advanced inverse. Nilpotence makes this algebra exact; the derivative and boundary source maps must still be in the established smooth solver class. A finite matrix check alone would not establish that analytic fact.

This supplies a scoped causal response construction. A gauge-independent Peierls bracket additionally needs the full boundary Ward/ghost intertwining and admissible gauge-invariant source class. The stationary gauge complex alone does not prove it on every nilpotent background. No arbitrary endpoint distribution, general microcausal product or quantum master equation is asserted. This distinction agrees with the explicit hyperbolicity and global hypotheses in [Khavkine's covariant phase-space analysis](https://arxiv.org/abs/1402.1282), and the boundary variational requirements in [Harlow and Wu](https://arxiv.org/abs/1906.08616).

The next central proof should therefore proceed in this order:

1. Construct transported gauge/sigma differences and a gauge-compatible approximation that controls (4) while preserving Gauss and the normal recovery identities.
2. Incorporate (10), the scalar first derivatives and the differentiated boundary fermion equation into that same constrained iteration; prove a common local theorem for a dynamical bosonic body.
3. Establish the complete boundary Ward/ghost intertwining for the allowed response sources and the corresponding gauge quotient.
4. Then construct the interacting regulator, matching and quantum action. Total PQ ultraviolet quality, physical vacuum/poles and the metric derivation of the selected action remain independent physical obligations.

The [42-check suite](FOUNDATION_COUPLED_2026-09-08_CHECKS.py) and [result](FOUNDATION_COUPLED_2026-09-08_RESULT.json) verify rational Fourier inverses, range obstructions, nilpotent response algebra, the Ricci/trace cancellation and the nonresonant two-mode identities. These are exact finite checks, not numerical evidence for a continuum existence theorem or a physical prediction. The [validation manifest](FOUNDATION_COUPLED_2026-09-08_VALIDATION.json) records independent reviews, preserved earlier artifacts and manuscript checks. The updated programme status and 463-page monolith distinguish the explicit coupled solution, the a priori estimate, the remaining nonlinear theorem and the unchanged quantum/selection gaps.
