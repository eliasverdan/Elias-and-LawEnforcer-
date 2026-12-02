# Retained finite gauge constraints and recovery of the physical equations

Date: 2026-09-08. Foundation step 9. This note gives the constraint-recovery identity required by an off-shell reduced evolution. It concerns the selected S2 action in the same fixed reference Coulomb chart. It neither discards the finite Gauss equations nor imposes arbitrary time histories for them.

## 1. Which finite group is retained

Let K0 be the compact stabilizer group of the selected reference configuration, with Lie algebra ker R0 of dimension nine at the generic Wilson angle. Its elements are parallel with respect to the reference connection and preserve the reference endpoint reductions and sigma value. They need not be constant in the chosen edge frame. They are independent of the base spatial coordinate.

The reference kinetic inner product and ghost kernel complement can be chosen K0-invariant because the reference action and its fixed endpoint data have that symmetry. A normal sigma chart for the invariant target metric is K0-equivariant. Thus K0 preserves the fixed reference Coulomb slice, including the joint normal/sigma value row. It also preserves the chosen complementary parameter space. The relative PQ Dirichlet block contributes no constant residual parameter.

This is a fixed reference symmetry, not the assertion that every nearby field has the same stabilizer. The complement remains the specified one even when the moving field's unprojected ghost kernel changes.

Split the temporal potential as

\[
 A_0=\alpha+a,\qquad \alpha\in W_\perp,\quad
 a(t)\in\mathfrak k_0 .
 \tag{1}
\]

Keep a while solving the complementary temporal Euler equation for alpha. Write the solution as alpha_*(q,v,a). The positive complementary orbit form and ordinary Robin/relative inverse determine it in the local chart. Substitute this solution in the **full** action, including its topological first-order term, to obtain the partially reduced Lagrangian L_red(q,v,a).

Because alpha_* is stationary in alpha, differentiation of L_red with respect to q,v,a contains no missing first-variation contribution from the derivative of alpha_*. The derivatives of alpha_* do enter its second variation. This is the action-level envelope identity; it is not permission to freeze the inverse when forming a Newton derivative.

The complementary solution is K0-equivariant by uniqueness of the ordinary ghost solve. The reduced Lagrangian therefore retains the time-dependent finite K0 gauge invariance inherited from S2. Local infinitesimal invariance suffices here; possible integer changes of the topological action do not change the compact-time local identity.

## 2. The exact finite Noether identity

Use the existing gauge convention A^g=g^-1 A g+g^-1 dg. Define T_q xi to be the actual induced infinitesimal action of the residual group on the fixed slice. For a time-dependent xi(t) in k0,

\[
 \delta q=T_q\xi,\qquad
 \delta a=\dot\xi+[a,\xi].
 \tag{2}
\]

Define variational residuals with the sign convention

\[
 \delta S_{\rm red}
    =\int\bigl(\langle E_q,\delta q\rangle+
                         \langle\mu,\delta a\rangle\bigr)\,dt .
 \tag{3}
\]

The first pairing includes all bulk, independent boundary and natural conormal terms. The second is the finite residual Gauss component, including the canonical momentum shift from the mixed term. It is the derivative of the reduced action with respect to a, equal to the corresponding derivative of the original action because its complementary alpha equation has been solved.

For definiteness let ad_a^* denote the transpose defined by
<ad_a^*mu,xi>=<mu,[a,xi]>. Inserting (2) into (3), integrating the compact-time derivative and using arbitrary xi gives

\[
 \dot\mu-\operatorname{ad}_a^*\mu=T_q^*E_q .
 \tag{4}
\]

This is an off-shell identity of the partially reduced action. At finite temporal gauge a=0,

\[
 \dot\mu=T_q^*E_q .
 \tag{5}
\]

Every smooth a(t) can locally be put in this gauge by the finite group ODE, with the initial group element fixed. The reference slice remains preserved under that transformation. Fixing this temporal gauge is not the same as setting mu to zero in the action before varying.

For a forced or intermediate reduced evolution E_q=f, its finite Gauss residual is driven by T_q^*f. No homogeneous Ward condition on an arbitrary off-shell f is needed to state that evolution problem. At a source-free zero of the reduced equation, E_q=0, a compatible initial value mu(0)=0 implies mu(t)=0. The finite constraints have been recovered from their initial values and the exact equations.

Prescribing an arbitrary additional history mu(t)=k(t) would require

\[
 \dot k=T_q^*f .
 \tag{6}
\]

Consequently k and f are not independent output data for a right inverse. Adding all nine Gauss histories as freely prescribable rows would generally overdetermine it. Keeping the constraints initially and monitoring their identity is an actual reduction of the inverse problem, with no change in the physical equations.

## 3. Exact mechanical control of the signs and source count

Take two real components q and the rotation generator

\[
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
 L=\tfrac12|\dot q+aJq|^2-V(|q|^2).
 \tag{7}
\]

The transformation is delta q=-xi Jq and delta a=dot xi, so T_q xi=-xi Jq. At a=0,

\[
 E_q=-\ddot q-\nabla V,\qquad
 \mu=\dot q\cdot Jq,\qquad
 \dot\mu=\ddot q\cdot Jq
              =(-Jq)\cdot E_q .
 \tag{8}
\]

The potential term drops out by rotation invariance. This verifies (5) with the variational sign convention (3).

An arbitrary reduced force can have nonzero torque and drive mu away from zero. It is therefore incorrect to solve an arbitrary forced reduced equation while also requiring its Gauss residual to stay identically zero. Conversely, setting f=0 and imposing mu(0)=0 gives mu=0 without an extra evolution equation. The infinite graph system has the same finite Noether mechanism, with its actual integrated bulk and endpoint pairings replacing the finite dot product.

## 4. Complementary Gauss and the spatial gauge pressure

At a zero of the reduced evolution, complementary temporal Gauss already vanishes by its defining solve, and section 2 supplies its remaining finite components. The entire temporal Gauss equation is therefore zero.

The full spatial residual annihilates the tangent to the fixed slice. After retaining the natural boundary equations and using the actual augmented pressure representation, it has the form

\[
 E_{\rm spatial}=R_0p .
 \tag{9}
\]

This is the same pressure realization used in the [moving elliptic proof](FOUNDATION_REGULARITY_ELLIPTIC_2026-09-08.md), with its joint normal/sigma pairing and geometric pressure value restrictions. It is not an interior-only Helmholtz projection. Smooth solutions of the reduced system have the regularity needed for this realization.

Test the full spacetime gauge identity with complementary parameters. The temporal residual and its derivatives are now zero, so it yields

\[
 R^*E_{\rm spatial}=R^*R_0p=C^*p=0 .
 \tag{10}
\]

Here the spatial residual and R are coordinate pullbacks through the actual pointwise field chart Phi: R=(D Phi)^-1 times the physical gauge action. In particular the nonlinear sigma action is not replaced by a frozen physical generator basis. R is restricted to the same complementary parameter space and C=R0*R. Its ordinary cross ghost inverse is available in the fixed chart. With pressure normalized on the reference complement, (10) gives p=0. Thus the omitted spatial gauge directions satisfy their physical equation too.

The order matters: an arbitrary forced reduced equation can have nonzero mu and pressure. They disappear by the full identity at the final source-free zero with compatible initial constraints. Projecting an arbitrary force onto the fixed slice does not by itself establish (10).

Equations (9)–(10) use the actual complete source/conormal package. If an analytic reformulation splits that package into components, its zero must still imply the original variational equation. This condition belongs to the definition of the off-shell residual map and cannot be supplied by a separate independent Robin operator.

## 5. Harmonic Einstein recovery at the final zero

Use the Einstein frame with the already selected positive scalar kinetic metric, and write H_mu for the chosen harmonic gauge vector relative to the fixed reference connection. With a consistent curvature convention the reduced Einstein equation is written

\[
 G_{\mu\nu}-M^{-2}T_{\mu\nu}
   =\nabla_{(\mu}H_{\nu)}
                     -\tfrac12g_{\mu\nu}\nabla_\rho H^\rho .
 \tag{11}
\]

At the final zero the full scalar, gauge, sigma and messenger equations have been recovered, including their endpoint variations. Their diffeomorphism identity gives covariant conservation of the complete integrated stress. Taking the divergence of (11) then gives

\[
 \Box_g H_\nu+R_{\nu\rho}H^\rho=0 .
 \tag{12}
\]

The usual compatible initial harmonic gauge and its normal derivative give the zero solution of this homogeneous wave equation. The initial Einstein constraints remain premises; the initial gauge construction uses them to obtain the required harmonic subsidiary data. There is no spacetime boundary of the base slice T3 on which another gravitational boundary condition must be invented.

On an intermediate field, the matter residuals and the variation of the covariant divergence contribute source terms. Equation (12) must not be imposed homogeneously throughout a nonlinear iteration. Its homogeneous form is a conclusion at a zero of the complete reduced system.

This closes the finite-constraint and physical-recovery interface for such a reduced zero. Existence of that zero still requires the correctly specified off-shell inverse and a convergent nonlinear construction. The present identity alone proves neither that convergence nor arbitrary compatible initial-data realization.
