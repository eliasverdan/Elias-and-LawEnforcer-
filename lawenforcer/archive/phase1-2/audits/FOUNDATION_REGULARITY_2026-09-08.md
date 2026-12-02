# Moving tangent regularity and the remaining nonlinear construction

Date: 2026-09-08. Foundation step 8, continuing [the smooth pass](FOUNDATION_SMOOTH_2026-09-08.md). All results concern the same selected leading two-derivative action S2.

**The missing spatial upgrade of the moving tangent problem is now supplied near the selected stationary product.** The actual reduced graph stiffness has an ordinary bulk/independent-boundary elliptic estimate, with its pressure and Gauss boundary reconstruction retained. Combining it with the constructed smooth-in-time form evolution gives a smooth forced bosonic tangent solver along admitted smooth solutions in that chart. Finite-Grassmann continuation consequently extends from the stationary body to those moving bodies, subject to the complete initial superconstraints and boundary corners.

This does not construct an arbitrary new smooth nonlinear bosonic body. The remaining obstacle is a uniform nonlinear convergence argument. The present audit repairs compatible smoothing and identifies the residual terms needed in an iteration about fields which do not yet solve the equations.

The companion proofs are [spatial elliptic regularity](FOUNDATION_REGULARITY_ELLIPTIC_2026-09-08.md), [Gauss/mass and tangent reconstruction](FOUNDATION_REGULARITY_TANGENT_2026-09-08.md), [compatibility and smoothing](FOUNDATION_REGULARITY_COMPATIBILITY_2026-09-08.md), and [the off-shell nonlinear inverse](FOUNDATION_REGULARITY_OFFSHELL_2026-09-08.md). The [registration](FOUNDATION_REGULARITY_2026-09-08_REGISTRATION.md) fixes the scope.

The rebuilt working monolith has **470 pages**, with this pass in section 3.12, pages 31–33. The public checker records **87/87 passing finite controls**, including eight expected negative detections. These counts are separate from the continuum proof arguments.

## 1. The elliptic estimate uses the actual augmented fields

Let X^s be ordinary H^s on each finite spatial graph cylinder, plus H^s on the closed base for the independent eighteen-component sigma coordinate. The coefficient/radion and harmonic metric perturbations have their ordinary base H^s norms. These are component Sobolev norms, not powers of an operator whose regularity is being assumed.

The fixed reference Coulomb slice retains both its bulk divergence and the joint endpoint value row

\[
 P_{\rm allow}(n\rho a_r+C_0^*\chi)=0 .
 \tag{1}
\]

The natural physical conormal row moves with the body. Independent sigma cannot be replaced by a bulk trace.

Before eliminating temporal Gauss, the quadratic Lagrangian is

\[
 L_2=\tfrac12m(v,v)-m(v,R\alpha)+\tfrac12l(\alpha,\alpha)
                 +n(q,v)+j(q,\alpha)-\tfrac12k_0(q,q).
 \tag{2}
\]

With L=R*G R and Jq[epsilon]=j(q,epsilon), the true temporal equation is

\[
 L\alpha=R^*Gv-Jq.
 \tag{3}
\]

The separate auxiliary for the stiffness is eta=L^-1 Jq. Elimination produces the **positive** stiffness contribution J*L^-1J, as well as the retained derivative of the symmetric position–velocity form. Eta is not the velocity-dependent temporal potential alpha.

Retain eta and the pressure p imposing (1) and bulk Coulomb divergence. The resulting local saddle problem has a Stokes principal block for the vector and pressure, an ordinary Robin/relative ghost block for eta, and a second-order tangential sigma equation. The required orders are:

| Unknown or datum | Ordinary regularity at level s |
| --- | --- |
| bulk fields and independent sigma | H^(s+2) on their respective spaces |
| Coulomb pressure | bulk H^(s+1) |
| stiffness Gauss auxiliary | bulk H^(s+2) |
| bulk and independent sigma equation sources | H^s |
| first-order natural conormal sources | boundary H^(s+1/2) |
| fixed value and joint normal/sigma sources | boundary H^(s+3/2) |

At the reference, a direct decaying half-space calculation verifies the complementing condition: the allowed absolute/slip rows and the forbidden tangential/pressure rows kill every nonzero-frequency decaying Stokes amplitude. The scalar and ghost blocks have the ordinary mixed Laplacian check. Small principal perturbations preserve the positive boundary-symbol margin.

The couplings to independent sigma are lower in these scales. For example, a first derivative of a bulk H^(s+2) trace lies in boundary H^(s+1/2), which is half a derivative better than the sigma equation requires. Conversely a sigma gradient is H^(s+1), better than the conormal target H^(s+1/2). The compactness of these couplings on the closed base, the mixed elliptic estimate, and the shifted variational uniqueness yield

\[
 \|q\|_{X^{s+2}}+\|p\|_{H^{s+1}}+\|\eta\|_{H^{s+2}}
 \le C_s\big(\|f\|_{X^s}
       +\|h_N\|_{H^{s+1/2}}+\|h_D\|_{H^{s+3/2}}
       +\|\hbox{affine auxiliary data}\|_s+\|q\|_H\big).
 \tag{4}
\]

The companion proof specifies the affine auxiliary data. A strong Sobolev solution is identified with the previously constructed weak solution by uniqueness. This is the step which supplies weak-to-strong regularity; an estimate restricted to already smooth fields would not have been enough.

The chart, positive lengths, fixed endpoint ranks and complementary ghost gap are explicit premises. Constants depend on finitely many assembled coefficient norms at each order. There is no uniform collapsed-edge or changing-stabilizer assertion.

## 2. The reduced mass has an explicit higher-order inverse

Use the fixed reference adjoint, the fixed complementary gauge map R0 and its closed slice H0. Put

\[
 C=R_0^*R,\quad L=R^*G R,\quad
 \Pi=I-RL^{-1}R^*G,\quad M=J_0^*G\Pi J_0 .
 \tag{5}
\]

Here J0 is the inclusion of H0, distinct from the stiffness-source operator J in (3). The cross operators C and C* are ordinary Robin/relative elliptic perturbations of the reference ghost on its fixed complement. The exact inverse is

\[
 M^{-1}
 =(I-RC^{-1}R_0^*)G^{-1}
                   (I-R_0(C^*)^{-1}R^*)\big|_{H_0}.
 \tag{6}
\]

To see this, write w=Pi u. Its equation is Gw=f+R0 p, and its transverse Gauss condition determines p through C*. Restoring the fixed slice determines u=w+R a through C. Both factors in (6) are therefore required.

Ordinary Robin regularity makes each factor bounded on every X^m, including its time derivatives. The actual S2 mechanical multiplier preserves the geometric internal value restrictions: it mixes base spatial components through the base metric and has no base–graph-normal shift. The last cross projection restores the joint row (1). It does not preserve the moving stiffness operator domain, and is not claimed to do so.

The derivative counting also distinguishes shift terms. A shift-generated mixed term with one derivative on q and one on the gauge test parameter makes R L^-1 J_shift an order-one map. Its position–velocity cross term and the time derivative of that term remain first order. The quadratic J_shift* L^-1 J_shift contribution is second order and remains in the stiffness principal symbol. None of these orders can be inferred by counting only the two derivatives gained by the ordinary ghost inverse.

## 3. Smooth moving-body BT and finite Grassmann continuation

The previous pass constructed u in C-infinity(time;V) for the coupled form equation, where V=H0 intersect X1. Equation (4), the mass maps (6), and the first-order gyro and metric/scalar source estimates now recover every spatial derivative.

The safe induction has two levels. Suppose every time derivative is in X^r. Use the equation first to improve u to X^(r+1). Then ascend the time-jet index: terms from differentiating the stiffness act on lower time jets which have already gained X^(r+1). The actual differentiated conormal is

\[
 C_N(t)u^{(j)}
 =h_N^{(j)}-\sum_{\ell=1}^j{j\choose\ell}
                         C_N^{(\ell)}(t)u^{(j-\ell)}.
 \tag{7}
\]

These terms have exactly the required trace orders. After all time jets have gained one spatial derivative, repeat the spatial induction. Applying the same estimates to time differences proves continuity and then smoothness in the ordinary spacetime component spaces.

Thus BT, the named smooth forced bosonic tangent requirement, is supplied **along a prescribed on-shell smooth body remaining in the positive principal chart**. The force must satisfy the full gauge and diffeomorphism identities, including boundary sources. Complementary temporal reconstruction and the harmonic subsidiary then propagate compatible constraints. The finite residual Gauss equations are retained. The four gravitational mean conditions belong to the stationary torus constraint problem; they are not relabelled as four universal conserved numbers on every moving body.

Combine BT with the already proved smooth forced body Dirac theorem. At each new even Grassmann degree the unknown coefficient solves BT with known lower-degree forcing; at each odd degree it solves the body Dirac problem. The action identities give the required source relations once the lower-degree equations hold. For every fixed finite Grassmann algebra this gives a finite induction, provided the initial superconstraints and complete corners are satisfied. It applies, for example, to an admitted nonanalytic moving body from the preceding colour/gravity sector. No existence claim for arbitrary untested odd data or an infinite-degree limit is made.

## 4. Concrete approximation repairs and the remaining gap

Reference Neumann heat smoothing cannot approximate an arbitrary smooth form-domain field in H2. The interval field u(r)=r proves it: every heat-smoothed field has zero endpoint derivative, whereas u does not. Continuity of the derivative trace rules out H2 convergence.

The compatibility construction instead extends the bulk fields, smooths in ordinary coordinates, corrects only fixed geometric/augmented value rows using an explicit Fourier-collar trace lift, and then applies the fixed reference Coulomb projection. For each specified finite collection of grades this preserves the reference slice and has ordinary smoothing/approximation estimates. A causal kernel supported strictly in the past preserves every flat initial time jet. Finite moment correction provides the required finite approximation order. Explicit finite Robin corner corrections are also supplied for the scalar/source factor; a full coupled nonlinear corner projector is not claimed.

For one fully compatible initial datum, one Borel extension can be fixed once and a flat correction sought. This does not require a continuous linear Borel section on unrestricted jet sequences; such a section does not exist in the product topology.

The other necessary repair is the off-shell Ward identity. If E(U) is the full residual, then

\[
 R_U^*E'(U)h=-(D R_U^*[h])E(U).
 \tag{8}
\]

The right side vanishes on a solution and remains on an intermediate iterate. A nonlinear chart also adds its residual times chart-curvature term to the pulled-back Hessian. These terms must be retained when constructing the inverse for a nonlinear iteration.

The remaining central requirement is therefore **a complete off-shell reduced/gauge-fixed inverse with a fixed derivative loss, followed by a compatible iteration and a common-time convergence proof**. The new smoothness bootstrap can spend two additional time derivatives per spatial gain; it does not itself give that fixed-loss estimate. Initial constraint and corner realization and the final subsidiary equations remain part of the task.

The [exact-check suite](FOUNDATION_REGULARITY_2026-09-08_CHECKS.py), [result](FOUNDATION_REGULARITY_2026-09-08_RESULT.json) and [artifact validation](FOUNDATION_REGULARITY_2026-09-08_VALIDATION.json) distinguish finite identities from the written PDE arguments. The [regularity build record](../paper/MONOLITH_REGULARITY_BUILD_2026-09-08.json) records the synchronized monolith and rendered-page review. Historical numbered gates and frozen deposits are retained. This advance establishes a larger classical tangent construction; it does not derive the action uniquely from metric geometry, select an observed vacuum, prove total PQ quality or construct quantum gravity.
