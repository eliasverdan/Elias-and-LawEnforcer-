# An off-shell reduced evolution map for the selected graph action

Date: 2026-09-08. Foundation step 9. This is a new note; all earlier artifacts are unchanged. The physical action is exactly the selected leading two-derivative S2 in [FOUNDATION_ACTION](FOUNDATION_ACTION_2026-09-07.md), with its actual graph, independent sigma, relative PQ/messenger, Wilson and mixed topological terms. The construction below concerns the ordinary bosonic body. The previously established finite-Grassmann induction subsequently supplies the odd coefficients; it is not a commuting-spinor approximation to the body.

**Scope.** We specify an off-shell reduced/harmonic residual map with a pressure representative of its natural source package. Its derivative has a smooth zero-initial-jet inverse in the existing form/elliptic class on the fixed positive principal neighborhood. Its evolution forcing is unrestricted by a homogeneous physical Ward identity. The finite Gauss and harmonic residuals are retained and recovered at a zero of the map from compatible initial constraints. A fixed-loss tame bound and a convergent nonlinear iteration are separate statements.

## 1. A fixed chart, not a moving implicit projection

Work on the same compact T3 graph slab, with fixed positive lengths and endpoint ranks, and within the principal-coefficient neighborhood of [FOUNDATION_REGULARITY_ELLIPTIC](FOUNDATION_REGULARITY_ELLIPTIC_2026-09-08.md). Use Einstein variables g_E=b g_J and the selected positive radion/coefficient target. The Einstein metric has signature (-+++). Denote the base fields by z=(g_E,b,c) and spatial graph coordinates by q: the edge connections, the eighteen independent sigma coordinates and the relative PQ/messenger fields. All bundles, endpoint reductions and the global sector are those already selected.

Choose the pointwise sigma chart by the invariant exponential map at the reference reduction; use affine connection and messenger coordinates and a positive local coordinate for b. Let Phi(z,q) be this actual field chart. Impose the **fixed reference** Coulomb condition on q, including its joint value row,

\[
 R_0^*q=0,\qquad
 P_A(n\rho a_r+C_0^*\chi)=0,\qquad P_D a_i=0.          \tag{1}
\]

The relative PQ value restrictions remain those of its own gauge group. R0* includes the weak endpoint pairing. Let H0 be the reference weak Coulomb space and V=H0 intersect X^1, with X^m the ordinary bulk H^m plus independent boundary H^m component space. Write J0 for its inclusion. Here Phi is evaluated on this fixed linear slice; no field-dependent projection is silently composed with each variation.

Let K0 be the nine-dimensional generic reference stabilizer group, with Lie algebra k0. It acts on the actual reference data by isotropy. The invariant sigma exponential is K0-equivariant, the affine connection/messenger chart is equivariant because the reference fields are fixed, and the reference kinetic pairing is invariant. Thus H0 and its orthogonal gauge-parameter complement W are K0-invariant. The nonlinear residual K0 action on the slice has infinitesimal generator K(q):k0 to H0. The full coordinate gauge differential r_U, where U=(z,q), is the pullback by D Phi of the actual spacetime gauge action. In particular the cross operator below is R0* r_U in these coordinates, not an identification of the physical sigma tangent with a frozen matrix.

Retain the decomposition of the temporal gauge potential

\[
 A_t=\alpha+\iota_0\lambda(t),\qquad
 \alpha\in W,\quad \lambda(t)\in\mathfrak k_0 .        \tag{2}
\]

There is no inverse assigned to k0. Its temporal variable is retained through the action reduction, and its initial Gauss constraints are retained afterwards.

## 2. Complementary Gauss is eliminated in the action

At fixed U, its time derivative and lambda, the exact bosonic S2 Lagrangian has the form

\[
 \mathscr L
 =\mathscr L_0(U,\dot U,\lambda)
       +\tfrac12\langle\alpha,L_U\alpha\rangle
       -\langle\mathcal B_U(U,\dot U,\lambda),\alpha\rangle,
 \qquad L_U=r_U^*G_Ur_U\big|_W .                       \tag{3}
\]

This formula defines B exactly as minus the alpha derivative at alpha=0. The gauge, sigma and messenger kinetic densities are squares of expressions affine in temporal gauge potentials, so their second alpha derivative is precisely the positive orbit form displayed. It includes all bulk/endpoint charge terms. The mixed topological five-form contains at most one temporal differential in each nonzero monomial, so it is linear in temporal potentials and has zero velocity Hessian. The Wilson potential contains no temporal gauge potential. L_U is therefore the actual positive ordinary Robin/relative gauge form, with the finite complement restriction. Its weak definition retains its natural temporal boundary equation. G_U is the selected positive mechanical kinetic multiplier, not the gravitational action Hessian.

The local two-derivative density makes B affine in the velocities. Its remaining terms are smooth functions of the local spatial jets, including the first-derivative field strengths in the topological density. Base shift contributions are kept: they contain the previously identified two-derivative weak Gauss source and its boundary sigma derivative. They are not declared order zero.

The unique complementary stationary value and the exact reduced action are

\[
 a(U,\dot U,\lambda)=L_U^{-1}\mathcal B_U,
 \qquad
 \widehat S[U,\lambda]
 =\int\left(\mathscr L_0
       -\tfrac12\langle\mathcal B_U,L_U^{-1}\mathcal B_U\rangle\right)dt.
                                                               \tag{4}
\]

Every inverse in (4) is the ordinary weak Robin/relative inverse, with its actual inhomogeneous natural data. No interior-only inverse is used. The envelope identity S_alpha=0 holds for **every** U in the chart, including non-solutions. Therefore the first derivative of (4) is the original field variation at alpha=a; it is not a truncation which neglects Da.

Since L_U has no velocity dependence and B is affine in velocities, (4) still contains only first time derivatives in its action density. Its Euler map is second order in time. Differentiating the elliptic functional does not introduce an extra time derivative or a new propagating temporal gauge field.

For later use the exact first and second derivatives are

\[
 \begin{split}
 a_h&=L^{-1}(\mathcal B_h-L_h a),\\
 a_{hk}&=L^{-1}(\mathcal B_{hk}-L_{hk}a-L_h a_k-L_k a_h),\\
 (L^{-1})_h&=-L^{-1}L_hL^{-1}.
 \end{split}                                                   \tag{5}
\]

They differentiate both the coefficients and all natural boundary sources. For example L_h a contributes its conormal coefficient variation as well as its interior coefficient variation. The all-order ordinary maps proved in [FOUNDATION_REGULARITY_TANGENT, sections 2–4](FOUNDATION_REGULARITY_TANGENT_2026-09-08.md) apply to these expressions. Smooth h, h_t produce a smooth a_h; at a component order m the kinetic contribution requires h_t in X^m and the shift contribution requires h in X^{m+1}. Parameter derivatives have the corresponding product terms. These are smooth finite-seminorm maps, without an assertion here of a fixed-loss tame bound.

At quadratic order (4) reproduces L alpha=r*Gv-Jq. Its stiffness auxiliary eta=L^-1Jq is minus the true temporal alpha at zero velocity. The stiffness contribution is plus J*L^-1J, with the derivative of the symmetric velocity-position cross form retained. This checks the sign against the actual action rather than choosing a convenient positive auxiliary independently.

## 3. Evolution residual, natural rows and pressure

Temporarily allow the full smooth coordinate variations in Phi when taking the variation of (4); restrict its arguments to the fixed slice afterwards. Denote the resulting spatial variational residual by E_hat_q. Our Euler convention is delta S=integral <E,delta U>, so E is partial L/partial U minus the time/spatial divergence of the momentum. All independent sigma equations and allowed natural rows are included in this pairing.

The intrinsic reduced residual is J0* E_hat_q in V*. To avoid an ambiguity between a raw force tuple and its Coulomb projection, use the equivalent pressure presentation

\[
 \mathcal F_q(U,p)
      =\widehat E_q(U,\lambda=0)-R_0p .                 \tag{6}
\]

Here p is a complementary Coulomb pressure, with its actual geometric gauge-parameter values. q already satisfies (1); p is an auxiliary variable, with no independent Cauchy data or pressure Neumann equation. Equation (6) is understood in the full natural variational pairing and its local saddle realization. The independent spatial natural rows and independent sigma equation are part of the output. It does not replace their sources by bulk delta densities. The local pressure and stiffness-Gauss formulation, including the different orders of these two auxiliaries, is the one in [FOUNDATION_REGULARITY_ELLIPTIC, (7)–(15)](FOUNDATION_REGULARITY_ELLIPTIC_2026-09-08.md).

For an explicit smooth source scale take a fixed q0>=4 and

\[
 Z_m=\sum_{j+k\le m}\|\partial_t^j u\|_{L^2_tX^{q_0+k}}.
                                                               \tag{7}
\]

Use U variations in Z_{m+2}, pressure in the corresponding Z_{m+1} bulk space, ordinary bulk/independent-sigma/base equation sources in Z_m, and natural source norms

\[
 \sum_{j+k\le m}\|\partial_t^j h_N\|
                _{L^2_tH^{q_0+k+1/2}_{\partial}} .       \tag{8}
\]

The pressure representative absorbs the longitudinal force ambiguity; hence the force tuple in (7)–(8) is not restricted by a homogeneous gauge Ward equation. No freely independent pressure Neumann datum or time-dependent finite Gauss constraint is appended. Fixed essential/value rows belong to the unknown space; any affine version must have its compatible joint lift. For the inverse construction below use the smooth intersection of these spaces with every initial time jet zero. Flat data have the complete homogeneous linear corner hierarchy. General initial data require the previously specified nonautonomous compatibility hierarchy instead.

In particular all spatial boundary residuals are varied before using an on-shell current identity. The complement equation in (4) includes the temporal natural boundary Gauss row. Finite-dimensional complement projection changes its bulk finite-mode equations, not the localized natural boundary equation. Thus lowering the spacetime index to use the physical normal currents is legitimate after that complementary equation is imposed; a nonzero arbitrary Gauss boundary residual may not be discarded in the same conversion.

## 4. The exact harmonic Einstein residual

Fix a smooth reference connection hat Gamma on the base and set

\[
 H^\rho=g^{\alpha\beta}(\Gamma(g)^\rho_{\alpha\beta}
                              -\widehat\Gamma^\rho_{\alpha\beta}),
 \quad C_\nu=g_{\nu\rho}H^\rho,\quad
 (D_gC)_{\mu\nu}=\nabla_{(\mu}C_{\nu)}
                          -\tfrac12g_{\mu\nu}\nabla_\rho C^\rho.
                                                               \tag{9}
\]

Use the Einstein-frame stress tensor T of the **whole** selected scalar and graph action, with the complementary alpha evaluated at (4). The metric equation in the map is

\[
 \mathcal F_g=M^2(G_{\mu\nu}-D_gC_{\mu\nu})-T_{\mu\nu}.
                                                               \tag{10}
\]

Equivalently use its invertible trace-reversal to obtain Ricci minus symmetrized gradient C minus the trace-reversed stress. Multiplying a residual by this U-dependent invertible tensor is part of the map and must itself be differentiated. The z scalar rows are their actual reduced-action Euler derivatives. Equation (10) is a hyperbolic gauge reduction, not an extra demand that H vanish on every off-shell input. There is no spacetime boundary on the T3 base; the internal boundaries have already entered T and the matter/source pairing.

For h_mu nu=delta g_mu nu the terms which must be retained include

\[
 \begin{split}
 \delta\Gamma^\rho_{\mu\nu}
  &=\tfrac12g^{\rho\sigma}
       (\nabla_\mu h_{\nu\sigma}+\nabla_\nu h_{\mu\sigma}
                                  -\nabla_\sigma h_{\mu\nu}),\\
 \delta H^\rho
  &=-h^{\alpha\beta}(\Gamma-\widehat\Gamma)^\rho_{\alpha\beta}
                                  +g^{\alpha\beta}\delta\Gamma^\rho_{\alpha\beta},\\
 \delta C_\nu&=h_{\nu\rho}H^\rho+g_{\nu\rho}\delta H^\rho,\\
 \delta(\nabla_{(\mu}C_{\nu)})
  &=\nabla_{(\mu}\delta C_{\nu)}-\delta\Gamma^\rho_{\mu\nu}C_\rho.
 \end{split}                                                   \tag{11}
\]

The mixed second derivatives in delta Ricci cancel those in the first term on the last line. The principal metric operator is the usual diagonal wave operator after trace reversal. The terms C delta Gamma, h H, and the differentiated trace/reindexing factors do not vanish off shell. They are first or zeroth order in the unknown variation, with smooth body coefficients. The metric-to-matter stress variation has at most first derivatives of matter variations; the actual interval integrals and boundary source terms have the component bounds established in the gravity/tangent notes. Thus no physical homogeneous Einstein Ward restriction is imposed on the source of (10).

## 5. The exact derivative includes residual-chart terms

Let U=Phi(u) denote the pointwise physical chart before eliminating alpha, and let J_Phi=D Phi. Its Hessian is

\[
 D^2(S\circ\Phi)[h,k]
   =S''[J_\Phi h,J_\Phi k]
                 +\langle E,\Phi''[h,k]\rangle.          \tag{12}
\]

For the chosen sigma/scalar coordinates the second term is pointwise in h,k, with the full body residual as its coefficient. It includes the independent sigma residual and any original natural pairing affected by the chart. It is not removed by calling the background a coefficient field. After complementary elimination the exact additional Hessian is the Schur term

\[
 \widehat S''[h,k]
  =S_{UU}[h,k]-\langle S_{\alpha U}h,
                                      L^{-1}S_{\alpha U}k\rangle,
                                                               \tag{13}
\]

evaluated at alpha=a, with the chart contribution already present in S_UU. S_alpha=0 identically at this value, so there is no omitted S_alpha a_hk term. Formula (5) gives the same derivative directly. Equations (11)–(13), the derivatives of every coefficient and ghost inverse, and the fixed term -R0 delta p constitute the derivative of the actual map. Since R0 is fixed there is no invented delta R0 times p correction.

The off-shell body changes lower coefficient terms, not the positive mechanical mass or the principal endpoint rank. Its exact Hessian remains variationally symmetric before the harmonic metric replacement. In the graph block it is the same form class as before: positive reduced mass; symmetric stiffness with a coercive shift; first-order skew gyroscopic map; and lower maps. The shift-generated two-derivative Schur contribution remains in the spatial principal matrix. In the metric block use the positive componentwise harmonic-wave estimate and put the nonsymmetric lower differences in the permitted V-to-H maps. This is the auxiliary PDE symmetrizer, not a claim of positivity of the gravitational action Hessian.

The pointwise residual-chart correction is zero order in variations. The nonlocal correction is treated by (13), rather than being guessed to be zero order: its mass, shift and spatial contributions are precisely the ghost/mass/gyro/elliptic maps already proved. Their assembled coefficients use finitely many body jets; for this two-derivative action the local residual introduces at most two spacetime derivatives, together with the displayed ordinary elliptic maps. No coefficient equation is required for this classification. Large smooth lower coefficients may enlarge the coercive shift and estimates; the fixed positive principal neighborhood is still required.

## 6. A smooth off-shell linear solver

Fix any smooth U in that neighborhood, with the fixed value/slice rows, but not necessarily solving S2, the finite Gauss constraints or H=0. The derivative of (6), the scalar rows and (10) has a unique smooth solution (h,delta p) with every initial h jet zero for each smooth flat source tuple (7)–(8). It has continuous dependence in the corresponding smooth compatible-data topology. No homogeneous physical Ward condition is required of this source.

The proof uses constructions already established, with the exact derivative in section 5 inserted. On the fixed V, the smooth moving-form Galerkin proof and its joint shifted elliptic lift construct h in C-infinity(time;V) for an arbitrary smooth flat V* forcing. The independent natural forcing is retained in that lift. The all-order ordinary mass/gyro maps and the joint Stokes/Gauss/sigma elliptic estimate then recover every ordinary spatial derivative and the pressure. Differentiated natural rows contain their coefficient derivatives; they are not replaced by the homogeneous undifferentiated domain. This is a proof in smooth spaces, not an assumption that the source lies in every power of one frozen graph operator.

All hypotheses used by these analytic constructions are positivity, the fixed principal elliptic margin, smooth coefficient maps and the stated domains. They do not use the equations of the coefficient body. Hence the same proof applies to the off-shell derivative, whose additional terms have been explicitly identified above. With the variational convention used here, multiply the matter Euler rows by minus one to put their time mass in the positive form convention; the forcing and pressure sign change with the same row transformation. This is an invertible choice of residual coordinates, not a change of equation. Uniqueness is the zero-data variational energy argument; pressure uniqueness uses its fixed finite complement. The endpoint and gauge reconstruction are the actual joint elliptic ones, not a projection of a bulk Fourier solution.

The inverse also depends smoothly on a smooth finite-parameter family of off-shell bodies with these common initial/value conventions. If L_U h=f denotes the full linearized pressure system, parameter differentiation gives L_U h_eta=f_eta-(D_eta L_U)h. The right side is a smooth flat source of the same natural package. The already proved inverse constructs h_eta; difference quotients and the finite-seminorm energy/elliptic estimates identify it with the actual derivative. Repeating this argument treats higher parameter derivatives. No coefficient derivative or moving natural row is discarded in this argument. This gives smooth dependence in the compatible smooth topology, without supplying a uniform tame bound for it.

Finite-order estimates in this proof depend on finitely many source and body seminorms. This note does not yet supply one uniform fixed-loss tame estimate for their dependence on U. The sharper total-spacetime derivative count and high-low estimates are investigated separately in the tame companion. Smooth solvability of each derivative is the result established here.

## 7. Residual Gauss and physical reconstruction at a zero

Define the finite Gauss residual by

\[
 \mu(U,\dot U,\lambda)=\partial_\lambda\widehat{\mathscr L}.
                                                               \tag{14}
\]

The K0-equivariance in section 1 makes (4) invariant under time-dependent K0 gauge transformations. With delta q=K(q)xi and delta lambda=dot xi+[lambda,xi], its exact variational identity gives

\[
 \dot\mu=K(q)^*\widehat E_{\rm red}
                                      +\operatorname{ad}_\lambda^*\mu .
                                                               \tag{15}
\]

All spatial bulk, independent sigma and natural row pairings enter the right side. The chosen temporal gauge is lambda=0. One does not solve an inverse for the finite group; this gauge is imposed by its ordinary time-dependent group action. K(q) is tangent to H0, so K(q)*R0p=0. Consequently the pressure version (6) has dot mu=K(q)*F_q at lambda=0.

Differentiating (15) on an arbitrary body gives a residual term (D K(q)*[h]) E_hat_red, as well as K(q)*delta E_hat_red. This is the concrete inhomogeneous constraint equation for the off-shell linear response. It explains why an arbitrary evolution force is allowed and why the finite Gauss function cannot simultaneously be specified as an unrelated source. At a zero of the evolution map, mu is constant; compatible initial mu=0 implies mu=0. Together with (4) this restores **all** temporal Gauss equations.

At that stage the full spacetime gauge identity, including all boundary actions, implies r_U*E_hat_q=0. From (6) at zero residual, E_hat_q=R0p, hence

\[
 (R_0^*r_U)^*p=0 .                                      \tag{16}
\]

The ordinary cross inverse on W proves p=0. All spatial physical equations and natural rows therefore vanish. This uses the coordinate gauge differential and the full natural pairing; it does not infer the unprojected equations merely from a vanishing Coulomb projection. The finite residual directions have already been handled by (15).

Finally set E_phys=M^2 G-T and let N(e)_nu=div T_nu denote the actual matter Noether expression in its full matter residual tuple e. The Bianchi identity and (9)–(10) give

\[
 \Box_g C_\nu+R_\nu{}^\rho C_\rho
   =-\frac{2}{M^2}\big(\nabla^\mu\mathcal F_{g,\mu\nu}
                                                  +N(e)_\nu\big).
                                                               \tag{17}
\]

At the zero just reconstructed, e=0 and F_g=0. The harmonic subsidiary is homogeneous. Initial C=0 and the full Einstein constraints imply its zero normal derivative through the reduced equations; its wave uniqueness then gives C=0. This recovers the physical Einstein equation. The integrated graph stress is conserved here because the complete graph and boundary equations hold; its conservation was not imposed on the arbitrary off-shell input. The standard harmonic mechanism is described in [Friedrich–Rendall, sections 4–5](https://arxiv.org/pdf/gr-qc/0002074); equations (14)–(17) supply the actual graph/gauge residual bookkeeping needed for its use here.

## 8. What this does and does not close

The off-shell evolution map and its smooth linear inverse are now specified, with finite residual constraints, natural source rows and every residual-dependent linearization term retained. The unconstrained forcing is for this reduced pressure/harmonic map, not for the unreduced physical Euler operator. Complete initial Einstein/Gauss constraints and the full corner hierarchy remain substantive input.

A nonlinear convergence theorem still requires the appropriate uniform tame estimates and a compatible approximation/iteration on a common time interval. No such conclusion follows from separate smooth inverses alone. The present result does not select the action or vacuum from metric geometry, remove higher-order EFT matching data, prove total PQ quality, or supply a quantum theory.
