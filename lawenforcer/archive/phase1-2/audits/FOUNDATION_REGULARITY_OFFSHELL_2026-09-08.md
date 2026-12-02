# The nonlinear inverse must retain its equation residual

Date: 2026-09-08. Foundation step 8. This note audits the precise bridge from a smooth physical tangent theorem to a nonlinear construction for the selected two-derivative action S2. It does not add fields, counterterms or boundary conditions.

## 1. An exact identity distinguishes two linear problems

Let E(U) be the full Euler–Lagrange residual, including the independent sigma equation and natural boundary rows. Let R_U epsilon be the full allowed spacetime gauge variation. The source-free action identity, with compact temporal support, is

\[
 \langle E(U),R_U\epsilon\rangle=0 .
 \tag{1}
\]

All volume and boundary pairings are included. Differentiate in an arbitrary variation h:

\[
 R_U^*E'(U)h=-(D R_U^*[h])E(U).
 \tag{2}
\]

This identity holds before imposing the equations. On an exact body U it reduces to the homogeneous linear source Ward identity used in the physical tangent theorem. On an intermediate field with nonzero residual, the term on the right remains. An inverse whose source domain was defined by the homogeneous identity cannot simply be reused for this different problem.

There is a particularly revealing Newton check. The natural proposed source f=-E(U) satisfies R_U^*f=0 by (1). If one nevertheless solves the unreduced Newton equation E'(U)h=f, equation (2) also requires

\[
 (D R_U^*[h])E(U)=0 .
 \tag{3}
\]

The extra condition does not follow from source projection. The correct remedy is to differentiate a specified reduced or gauge-fixed equation and keep its residual terms. It is not to append (3) to the physical theory as a new restriction. An ordinary gauge-invariant Newton method need not be an appropriate local inverse in unreduced coordinates.

For an exact finite example, take the rotation-invariant action

\[
 S(x,y)=\tfrac14(x^2+y^2-1)^2,\quad
 E=(x^2+y^2-1)(x,y),\quad R=(-y,x).
 \tag{4}
\]

Then R dot E vanishes identically. For a variation h=(h_x,h_y),

\[
 R\cdot E'h=(x^2+y^2-1)(-y h_x+x h_y)
             =-(D R[h])\cdot E .
 \tag{5}
\]

The right side vanishes at an exact critical point, and can be nonzero elsewhere. This is an algebraic obstruction to a particular inference, not an instability or nonexistence theorem for the equations.

## 2. A chart contributes a residual term to the Hessian

For a configuration chart U=Phi(q), with J=D Phi, the pulled-back equation is the variational derivative of S composed with Phi. Its derivative obeys

\[
 D^2(S\circ\Phi)(q)[h,k]
 =D^2S(U)[Jh,Jk]
   +\langle E(U),D^2\Phi(q)[h,k]\rangle .
 \tag{6}
\]

The second term is zero on shell, but must be retained off shell. For a pointwise sigma target chart this contribution is algebraic in the varied fields, with a coefficient given by the body residual. It changes no highest derivative of the unknown variation. This provides one explicit, tractable correction.

For example, S(x,y)=(x^2+3y^2)/2 and Phi(t)=(t,t^2) give

\[
 (S\circ\Phi)''=1+18t^2,\quad
 J^*S''J=1+12t^2,\quad
 \langle S',\Phi''\rangle=6t^2 .
 \tag{7}
\]

Using only the middle expression would differentiate the wrong equation.

The full physical chart includes complementary Gauss elimination and the fixed reference slice. Its derivatives have nonlocal elliptic compositions, so the pointwise observation alone does not establish their operator order. The [all-order Robin and cross-projection identities](FOUNDATION_REGULARITY_TANGENT_2026-09-08.md) supply concrete ingredients for that audit. The eliminated action must be differentiated with its parameter-dependent inverses and source terms present. The zero-velocity stiffness auxiliary must also be distinguished from the actual temporal gauge potential.

Exactly the same issue appears in the diffeomorphism identity. Differentiating a covariant divergence changes its connection as well as its tensor argument. At a non-solution, terms proportional to the Einstein and matter residuals remain. The homogeneous harmonic subsidiary equation used for a final solution cannot be imposed on every approximate field without deriving the associated gauge-fixed residual equation.

## 3. A fixed compatible datum does not require a smooth Borel section

For one fixed smooth initial datum whose full formal corner hierarchy is compatible, choose one smooth Borel extension U_star realizing those jets. Its equation residual is flat at the initial time. Seek a correction v flat there, so that every initial jet is retained.

This construction does not require a Borel extension chosen continuously as a function of every unrestricted jet list. The [compatibility note](FOUNDATION_REGULARITY_COMPATIBILITY_2026-09-08.md) proves the distinction and constructs finite-grade smoothing which preserves zero-past support and the fixed geometric/slice rows. Nonlinear dependence on initial data, if obtained, can instead be proved from estimates for the final equations.

The initial Gauss/Einstein constraints and all corners are substantive premises. A spatial projection which preserves only the reference slice does not solve those nonlinear initial constraints. Using a fixed compatible datum keeps them satisfied initially; the complete action and subsidiary equations must then propagate them.

## 4. The remaining convergence requirement is now specific

The existing time-jet energy and spatial bootstrap give each smooth output seminorm in terms of finitely many body, source and initial seminorms. They do not yet give one fixed derivative loss across all grades. In particular, gaining one spatial derivative through the present bootstrap can use two more time derivatives. Iterating that argument is a smoothness proof but does not establish a bound with source order m plus a constant independent of m.

A useful nonlinear estimate would have the following form on a common interval and a fixed low-norm body neighbourhood:

\[
 \|h\|_m\le
 C_m(\|U\|_{m_0+\mu})
 \left[
   \|f\|_{m+\mu}
   +(1+\|U\|_{m+\mu})\|f\|_{m_0+\mu}
 \right],\qquad m\ge m_0 .
 \tag{8}
\]

Here the norms must include the actual bulk, independent sigma, natural conormal and pressure packages, and mu must be fixed. The inverse is for the exact derivative of the specified off-shell reduced/gauge-fixed residual map, on its actual zero-initial-jet source space. Its parameter derivatives need compatible estimates as well. Equation (8) is a target estimate, not a theorem proved by this pass.

To complete this route, the remaining work is:

1. Write that off-shell residual map, including (2), (6), temporal/pressure reconstruction and the harmonic boundary/source terms.
2. Prove a right inverse with a fixed derivative loss and appropriate parameter dependence, rather than only a family of separate smooth seminorm bounds.
3. Apply an iteration whose smoothing spaces, initial flatness, boundary rows and error bounds have all been verified; prove convergence on a common time interval.
4. Use the full source-free Noether identities of the converged equations and compatible initial constraints to recover the physical Gauss and harmonic conditions.

[Hamilton's original inverse-function theorem](https://www.ams.org/journals/bull/1982-07-01/S0273-0979-1982-15004-2/S0273-0979-1982-15004-2.pdf) requires an appropriate family of inverses and tame estimates near the field being solved for. Invoking its name does not supply those hypotheses for this graph problem. Likewise a flat subspace must have the smoothing structure required by the particular iteration theorem; Borel surjectivity alone does not give such a structure.

The result of this audit is an explicit repair to the proposed nonlinear linearization and a precise remaining estimate. It does not retract the on-shell tangent results, the constructed analytic developments or the smooth invariant sectors. It also does not claim an unrestricted smooth nonlinear existence theorem, a metric-selected action, a total PQ quality bound or quantum gravity.
