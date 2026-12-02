# Spatial regularity of the reduced augmented graph Hessian

Date: 2026-09-08. New successor. Historical artifacts, the Card and S2 are unchanged. This note proves a spatial elliptic estimate near the stationary product in the actual gauge–sigma/PQ sector. It concerns the selected two-derivative action, including its declared topological and Wilson terms, not an exact higher-curvature evolution equation.

**Result.** The reduced stiffness can be analyzed by retaining two different auxiliary variables: the pressure enforcing the fixed spatial Coulomb slice, and a complementary Gauss variable for the stiffness Schur term. The resulting local bulk system has the Stokes/ordinary-gauge elliptic principal part. The independent boundary sigma has its own second-order tangential elliptic equation. Its trace couplings to the bulk gain half a derivative in the stated Sobolev scales. The complementing condition, a Fredholm argument and the shifted variational uniqueness prove the estimate in section 6, including weak-to-strong regularity. This supplies the previously missing spatial estimate (17) of [FOUNDATION_SMOOTH_BOUNDARY_2026-09-08.md](FOUNDATION_SMOOTH_BOUNDARY_2026-09-08.md) on the specified small principal-coefficient chart. It is not a general nonlinear existence theorem.

The reference differential and source maps are those of [INTERACTING_DOMAIN_RESIDUE_2026-09-07.md](INTERACTING_DOMAIN_RESIDUE_2026-09-07.md). The actual nonlinear action and current conventions are those of [FOUNDATION_ACTION_GRAPH_2026-09-07.md](FOUNDATION_ACTION_GRAPH_2026-09-07.md). The background Coulomb slice is fixed as in [FOUNDATION_NONLINEAR_BOUNDARY_2026-09-08.md](FOUNDATION_NONLINEAR_BOUNDARY_2026-09-08.md). The variable metric, radius, target metric and background fields enter the coefficients of their actual Hessian; they are not replaced by free comparison coefficients.

## 1. Spaces and the fixed rows

Use the compact product spatial cylinders `Omega_e=T3 times [0,1]`, with the current two positive physical lengths. The base metric and dimensional coefficients may vary smoothly, but their principal coefficients stay in a sufficiently small uniform neighborhood of the stationary positive product. The time coordinate remains uniformly timelike. The geometric endpoint projectors and their ranks stay fixed. Junction collars are folded into a finite vector of half-cylinders; there is no interface at which a Dirichlet subspace changes rank along the base.

For integer s>=0 define ordinary component Sobolev spaces

\[
 X^s=\bigoplus_e H^s(\Omega_e;\text{bulk components})
                      \oplus H^s(T^3;\mathbb R^{18}).
 \tag{1}
\]

The bulk list includes the spatial connection components and, when present, the relative PQ connection and complex source messenger, written in real coordinates. The last summand is the independent sigma coordinate chi. These are not operator-power norms. Fixed positive reference weights give equivalent norms and do not change the regularity exponents.

Let R0 be the fixed reference spatial gauge differential. The closed Coulomb Hilbert space H0 is the weak kernel of R0*, and the form domain is V=X1 intersect H0 with the geometric essential restrictions. In coordinate-normal notation its admitted normal row is

\[
 P_A(n\rho a_r+C_0^*\chi)=0\quad\text{at J},
 \qquad P_A n\rho a_r=0\quad\text{at a far end},
 \quad P_D a_i=0.
 \tag{2}
\]

PA and PD denote the fixed allowed and geometrically forbidden internal subspaces. On the relative PQ gauge block the parameter is Dirichlet at both ends; the corresponding vector rows are the relative rows. The messenger has its actual natural source row, not an invented sigma trace condition.

The estimate will use q in X^(s+2), Coulomb pressure p in H^(s+1) on the edges, and stiffness Gauss auxiliary eta in H^(s+2) on the edges. A first-order natural conormal datum belongs to boundary H^(s+1/2); a prescribed value row belongs to H^(s+3/2). The independent sigma equation has source in H^s(T3). Pressure and eta have different orders and must not be counted as the same field.

## 2. The exact stiffness auxiliary, distinct from temporal Gauss

This section fixes the Schur complement without assuming that Gauss reconstruction is independent of velocity. Use the real quadratic action at the given smooth body, with q its spatial perturbation, v its time derivative and alpha its temporal gauge perturbation on the reference-stabilizer complement. After collecting terms, it has the exact form

\[
 L_2=\tfrac12 m(v,v)-m(v,R\alpha)
       +\tfrac12 l(\alpha,\alpha)+n(q,v)+j(q,\alpha)
       -\tfrac12 k_0(q,q),\qquad l(\alpha,\epsilon)=m(R\alpha,R\epsilon).
 \tag{3}
\]

All terms in (3) are the second variation of S2, including source, target-metric and mixed topological terms. In particular j includes both the velocity–position contribution evaluated on a gauge variation and the second variation of the gauge differential acting on the background velocity. The notation does not discard that latter term.

Write L=R* Mfull R and `Jq[epsilon]=j(q,epsilon)`. The actual temporal equation is

\[
 L\alpha=R^*M_{full}v-Jq.
 \tag{4}
\]

After eliminating alpha, the Lagrangian contains

\[
 -\tfrac12\langle R^*M_{full}v-Jq,
                 L^{-1}(R^*M_{full}v-Jq)\rangle.
 \tag{5}
\]

Thus the stiffness Schur contribution is **plus** J* L^−1 J. The auxiliary used below is

\[
 \eta=L^{-1}Jq,
 \qquad K_{red}=K_0+J^*L^{-1}J+\dot S.
 \tag{6}
\]

S is the symmetric part of the reduced velocity–position form, integrated once in time. Its time derivative is retained in the stiffness. The difference between eta and the velocity-dependent alpha of (4) is explicit. All inverses in (4)–(6) are the weak ordinary gauge Robin/relative inverses on the fixed complement. Finite reference-kernel projections are retained as finite equations; they are not inverted.

For clarity, j is local before this elimination. In a fixed smooth frame it is a finite sum of the following terms, with component contractions understood:

\[
 \begin{split}
 j(q,\epsilon)=&\sum_e\int_{\Omega_e}
 [\langle\partial_aq,J^{ab}\partial_b\epsilon\rangle
   +\langle q,J^b\partial_b\epsilon\rangle
   +\langle\partial_aq,\widetilde J^a\epsilon\rangle
                         +\langle q,J^0\epsilon\rangle]\,dV_*\\
 &+\sum_J\int_{T^3}
 [\langle\partial_i\chi,J_\Sigma^i\gamma\epsilon\rangle
   +\langle\chi,J_\Sigma^0\gamma\epsilon\rangle
                       +\langle\gamma q,J_\gamma\gamma\epsilon\rangle].
 \end{split}
 \tag{7}
\]

The symbols in (7) are defined as the indicated mixed derivatives of the local quadratic density (3), including its physical measures. They map the gauge-parameter index into the displayed q or chi index; this fixes every adjoint in (8)–(10). They are not newly selectable parameters. Covariant connection terms are included in the displayed lower coefficient matrices. The boundary part has at most one tangential derivative of chi and no derivative of a bulk trace. At zero base shift both the two-derivative bulk matrix J^(ab) and the sigma derivative matrix J_Sigma^i vanish. For a small base shift they are proportional to that shift. The mixed topological term is first order after variation and contributes to the lower matrices in (7); its endpoint variation vanishes by the relative PQ trivializations.

If the bulk principal part of L is `−partial_b(L^(bc) partial_c)+lower`, (6) means the local equation

\[
 L\eta=-\partial_b[(J^{ab})^*\partial_aq+(J^b)^*q]
                     +(\widetilde J^a)^*\partial_aq+(J^0)^*q.
 \tag{8}
\]

On allowed endpoint values its Robin equation has source

\[
 n_b[(J^{ab})^*\partial_aq+(J^b)^*q]
      +(J_\Sigma^i)^*\partial_i\chi+(J_\Sigma^0)^*\chi
                                      +J_\gamma^*\gamma q.
 \tag{9}
\]

On the geometric/relative forbidden gauge values eta is Dirichlet. The fixed-complement projection can add only the known finite-dimensional smooth reference modes to the right side, with their orthogonality equations. Equations (8)–(9), not a bulk-only Green function, define eta.

The bulk contribution J*eta in the q equation is

\[
 -\partial_a[J^{ab}\partial_b\eta+\widetilde J^a\eta]
                   +J^b\partial_b\eta+J^0\eta.
 \tag{10}
\]

Its natural q conormal includes `n_a[J^(ab) partial_b eta+Jtilde^a eta]` and the boundary Jgamma term. Its independent sigma equation includes `−partial_i(J_Sigma^i gamma eta)+J_Sigma^0 gamma eta`, with the transpose convention fixed by (7). If a normal value of a_r is tied to chi by (2), its variation also contributes the corresponding tied conormal to the sigma equation. These terms are retained; imposing an unrelated Robin row after taking the Schur complement would not be equivalent to S2.

The shift part of J has order two in the bulk source sense, with the first-order boundary chi source in (9); it is not H-bounded on arbitrary L2 configurations. Accordingly `R L^−1 J_shift` maps X^(m+1) to X^m. For its adjoint it is safest to retain the combined kinetic expression `one half ||Pi(v−T_beta q)||^2_Mfull`, after absorbing the gauge-exact part of the shift by Cartan's identity. T_beta is tangential transport and has no independent normal advection. The cross operator and its adjoint are first order because both Pi and Pi* have the actual all-order ordinary Robin maps. This verifies that dot S in (6) is first order rather than an omitted second-order local coefficient. Its time derivative uses mixed spacetime coefficient derivatives.

The operator dot S, the Wilson interval integral and other smooth first-order or zeroth-order Green compositions are lower-order maps in the Sobolev scales below. This statement uses the ordinary gauge inverse and its boundary Poisson maps, not just an interior symbol. Their all-order mapping follows from the ordinary Robin estimate with bulk H^r and boundary H^(r+1/2) sources. They are compact relative to a second-order X^(s+2)-to-X^s realization on the compact spatial graph.

## 3. Pressure formulation and actual boundary rows

Extend the spatial form from the slice to the full augmented H1 space with (2), and add the fixed gauge-fixing square `||R0* q||^2`. It vanishes, with its first variation, on the constrained slice. Introduce pressure p to impose the bulk Coulomb equation. The saddle equations are

\[
 \begin{split}
 k_0(q,v)+(R_0^*q,R_0^*v)+j(v,\eta)
           +(\dot S q,v)+(R_0p,v)+\lambda(q,v)&=F(v),\\
 j(q,\epsilon)-l(\eta,\epsilon)&=0,\\
 R_0^*q&=0.
 \end{split}
 \tag{11}
\]

The shift lambda is chosen sufficiently large for the reduced form to be coercive. Pressure is on the reference-kernel complement and has the geometric value restrictions of a gauge parameter. The finite orthogonality multipliers in the eta equation are included when needed. A nonzero affine source in that equation can be handled with the same ordinary Robin source spaces.

At the reference the first two graph blocks of the gauge-fixed q equation are exactly

\[
 -\Delta_x+A_0\quad\text{on each }a_i,
 \qquad -\Delta_x+A_1\quad\text{on }(a_r,\chi),
 \quad A_0=d^*d,\quad A_1=dd^*.
 \tag{12}
\]

At J the exact reference rows include `PA(n rho D_r a_i+C0* C0 gamma a_i)=0`, the normal–sigma row (2), and the independent boundary equation `−Delta_x chi−C0 gamma D_r a_r=f_Sigma`, in the fixed d/d* convention. In geometrically forbidden directions the tangential a_i values vanish and pressure has Dirichlet value. The complementary normal derivative row follows from the Coulomb equation and those tangential values; it is not an additional freely prescribed condition. At a far end the same allowed/forbidden rule applies, with no independent sigma coordinate there.

For the varying body the natural spatial conormal is obtained by varying k0+j+dot S in (11). Its leading q row is the actual weighted F_ri row, with the sigma gradient and the eta term (10) included. The current change is never approximated by differentiating only a fixed numerical matrix. The essential normal–sigma slice row remains (2), since it is the chosen gauge slice. The PQ vector uses the relative principal rows, and the messenger uses the scalar Neumann/Robin row from its source action. The profile, masses and source jets are smooth lower terms in this spatial problem.

The allowed pressure normal data is derived by the saddle equation, not prescribed independently. At the reference testing (11) with R0 epsilon, for epsilon in the reference ghost operator domain, gives `L0 p=R0* F` in the weak sense. A conormal source h_i contributes the boundary divergence of h_i to that equation. Thus h_i in H^(s+1/2) yields pressure Robin data in H^(s−1/2) and p in H^(s+1), exactly the order used here. There is no separate pressure Neumann condition to stack on (11).

## 4. Complementing condition: the explicit decaying modes

The reference bulk gauge/pressure principal symbol is Stokes after the harmless reference gauge-fixing square. Let r be inward, xi a nonzero tangential covector, and k=|xi|. A decaying homogeneous mode of

\[
 (-\partial_r^2+k^2)a+\nabla p=0,
 \qquad i\xi\cdot a_t+\partial_r a_r=0
 \tag{13}
\]

has

\[
 p=P e^{-kr},\quad
 a_t=(A_t-i\xi P r/(2k))e^{-kr},\quad
 a_r=(A_r+Pr/2)e^{-kr},
 \quad i\xi\cdot A_t+P/2-kA_r=0.
 \tag{14}
\]

For an allowed internal component the principal rows are `a_r=0` and `F_ri=0`. They give `A_r=0` and `A_t=−i xi P/(2k^2)`. The last equality of (14) is then P=0. Every amplitude vanishes. For a forbidden component the rows are `a_t=0` and `p=0`, and (14) again forces every amplitude to vanish. The normal derivative of a_r follows from the constraint in the latter case; prescribing it as another independent pressure datum would give the wrong count.

The stiffness auxiliary has the ordinary signed Laplacian principal block. Its homogeneous Dirichlet or Neumann decaying mode vanishes. The sign of that block in the saddle does not affect ellipticity. A messenger scalar has the same elementary mixed test. The independent sigma equation has principal `k^2 H_Sigma chi=0`, with H_Sigma positive, so chi vanishes at nonzero xi.

The bulk Douglis–Nirenberg weights can be taken as order 2 for q and eta, and order 1 for p; the divergence row has one less row order. Equations (13)–(14) verify the boundary complementing condition rather than inferring it from gauge invariance or form positivity.

At the reference the auxiliary principal cross matrix in (7) is zero. Perturbations of the metric and small shift change the finite bulk and boundary principal matrices continuously. Normalize k=1 and include the finitely many edge/internal blocks. The inverse boundary-symbol margin on this compact normalized set is positive by the explicit calculation. A single sufficiently small principal-coefficient neighborhood therefore preserves bulk ellipticity and the complementing condition. This neighborhood is fixed independently of the requested Sobolev order. High derivatives of the coefficients affect estimate constants, not the choice of a new shrinking principal neighborhood at every order.

## 5. The boundary sigma does not invalidate the bulk elliptic theorem

Treat chi initially as an independent boundary unknown. The ordinary bulk Stokes/auxiliary system, with its allowed/forbidden mixed rows, is an elliptic system in the sense just verified. The sigma principal equation is a uniformly elliptic second-order equation on the closed base. Their off-diagonal maps have the following exact regularity:

| Coupling | Regularity of its value for q,eta in H^(s+2), p in H^(s+1), chi in H^(s+2) | Required target |
|---|---|---|
| C0* chi in the normal value row | H^(s+2) | H^(s+3/2) |
| Tangential derivative of chi in a bulk conormal | H^(s+1) | H^(s+1/2) |
| First normal/tangential derivative of a bulk trace in the sigma equation | H^(s+1/2) | H^s |
| Pressure trace in the sigma equation | H^(s+1/2) | H^s |
| First derivative of the eta trace in the sigma equation | H^(s+1/2) | H^s |

Every displayed map gains at least half a derivative relative to its target. The compact Sobolev embeddings on T3 make these couplings compact between the stated domain and data spaces. The first normal derivative row tied to chi is included in the third row of the table. This is why assigning chi the regularity of an ordinary bulk trace would lose the useful half derivative and obscure the estimate.

The ordinary mixed-order elliptic estimate used for the bulk block is the Agmon–Douglis–Nirenberg boundary estimate: for a smooth properly elliptic system with smooth fixed-rank complementing boundary operators, the Sobolev norm at the assigned unknown orders is bounded by the equation and boundary norms at their assigned orders, plus a lower norm. The symbol, row ranks, smooth compact boundaries and absence of changing-boundary-type interfaces have all been checked above. The primary source is [Agmon, Douglis and Nirenberg, *Estimates near the boundary ... II*](https://doi.org/10.1002/cpa.3160170104). Absolute/vorticity Stokes pressure recovery is also treated directly by [Chen, Osborne and Qian](https://arxiv.org/abs/0901.0144); the present half-space calculation and augmented boundary table are independent of their nonlinear fluid problem.

Combining that bulk estimate with the ordinary closed-manifold sigma estimate and the compact table gives an elliptic Fredholm system for (11) at every integer order s. Smooth zeroth/first-order terms and the specified lower Green compositions are compact perturbations in these scales.

The reference index-zero bridge uses an actual existing inverse. At the stationary reference J=0 and dot S=0. Solve the ordinary weak pressure equation described at the end of section 3 on the ghost complement, then solve the shifted fixed product operator (12) with its full natural source tuple. That fixed product has the positive spectral inverse and ordinary component elliptic estimate proved in [FOUNDATION_SMOOTH_STATIONARY_2026-09-08.md](FOUNDATION_SMOOTH_STATIONARY_2026-09-08.md), equations (4)–(7); the independent A1 boundary coordinate and source lifts are part of that result. For first-order h in H^(s+1/2), the usual value/normal trace right inverses give the corresponding X^(s+2) lift. Testing the resulting product equation with R0 epsilon shows `(L0+lambda)R0* q=0`, hence q lies in the slice. The auxiliary is solved by the independent ordinary ghost inverse. This constructs the reference saddle inverse, rather than assuming the variable-coefficient result to prove its own index. Finite reference-kernel projections and orthogonality multipliers are balanced in precisely these inverses.

The index remains zero under continuous deformation within the fixed elliptic principal neighborhood. The coefficient path need not stay an exact solution of S2; its principal boundary symbol remains in the same complementing class. This is a Fredholm-index argument, not an assumption of positivity of every unshifted Hessian on that path.

Injectivity is the variational check which makes Fredholmness useful. For a homogeneous solution, eliminate eta by its second equation and test the first equation with q. The pressure term vanishes by the slice condition, giving the shifted reduced stiffness form. Its coercivity forces q=0. Coercivity of the complementary L then gives eta=0, and R0p=0 with the fixed complement gives p=0. Thus the shifted system is an isomorphism at each order. This also proves regularity of a weak solution: solve the strong Sobolev system for its given data, and use the same weak uniqueness to identify the solutions. No prior H2 regularity of the weak solution or preservation of moving operator domains by mollification was assumed.

## 6. The actual estimate and coefficient dependence

Let hN denote all independent first-order natural source rows and hD the fixed value rows, including an affine normal–sigma slice row when a supplied compatible lift is used. The isomorphism argument above uses homogeneous fixed value/slice rows. Its affine version is obtained only after such a lift, with its resulting equation sources retained. In particular a prescribed normal value cannot violate the finite divergence/flux compatibility and still be called freely admissible. Keep the divergence constraint homogeneous after the compatible lift, or include its actual induced divergence source with the corresponding pressure range condition. Then for every integer s>=0,

\[
 \begin{split}
 \|q\|_{X^{s+2}}+\|p\|_{H^{s+1}}
                  +\|\eta\|_{H^{s+2}}
 \leq C_s\big(&\|f\|_{X^s}
       +\|h_N\|_{H^{s+1/2}_{\partial}}
       +\|h_D\|_{H^{s+3/2}_{\partial}}+\|g_C\|_{H^{s+1}}
       +\|g_\eta\|_{H^s}
       +\|h_\eta\|_{H^{s+1/2}_{\partial}}+\|q\|_H\big).
 \end{split}
 \tag{15}
\]

Here gC is the optional actual bulk Coulomb divergence source after a value lift, with its finite range compatibility; it is zero in (11). Its explicit homogeneous-value lift is `q_C=R0 L0^+ gC`: the ordinary reference Robin estimate gives qC in X^(s+2), its fixed normal/value rows hold, and R0* qC=gC. Subtract it and retain its known equation and natural-row sources. The data g_eta and h_eta are an optional explicitly supplied affine bulk/Robin source for the stiffness auxiliary; they vanish for (6). f includes the independent sigma equation source in H^s. Gauge-parameter geometric value rows are homogeneous unless explicitly lifted. The H term allows the unshifted stiffness and its finite physical kernel; with a fixed coercive shift its inverse estimate has the corresponding full data norm instead. At an unshifted zero eigenvalue, existence requires the usual finite orthogonality conditions; regularity does not manufacture an inverse of that eigenvalue.

In particular, for the true reduced H operator and homogeneous natural source rows,

\[
 \|q\|_{X^{s+2}}\leq C_s
                  (\|K_{red}q\|_{X^s}+\|q\|_H).
 \tag{16}
\]

Its domain consists of the actual weak natural rows, not a frozen componentwise Robin domain. Equations (15)–(16) identify it with ordinary augmented Sobolev regularity and its physical rows. They do not define the norms through that operator.

One can state coefficient dependence without inventing numerical constants. Let Mk bound the C^k norms of the **assembled** bulk, boundary and target coefficient matrices in (7)–(11), their fixed-chart inverses, and the corresponding ordinary ghost Green coefficient data. Fix positive lower bounds for the physical metrics, the complementary ghost gap, the normalized complementing margin and the shifted form coercivity. At order s the localization and commutator proof of the elliptic estimate uses only finitely many such seminorms, for example M_(s+3) is sufficient. Differentiating the local equations costs at most two derivatives of q or eta and one of p; commutators have one fewer derivative of the unknown. Boundary commutators have the same one-order reduction, with the half-derivative table retained. The lower norms are interpolated and absorbed using the order-zero inverse estimate.

Consequently Cs can be chosen uniformly on sets with those fixed lower bounds and a fixed finite M_(s+3) bound. The original body fields enter the assembled coefficients through finitely many derivatives; taking their mixed spacetime C^(s+5) norm is a safe sufficient bound for this two-derivative action, including the time derivative in dot S. A spatial-only norm cannot replace it. This is an all-order finite-seminorm estimate on one principal neighborhood, not an assertion that its constants are independent of high body derivatives. A particular sharp tame polynomial needed for a nonlinear iteration is a further quantitative question.

Time or parameter differentiation of (11) produces the same operator acting on the new derivative, with lower derivatives of q,p,eta in its bulk and affine boundary sources. Therefore (15) also controls those differentiated moving rows, provided their actual source tuple is retained. It does not assert that a time derivative remains in the undifferentiated homogeneous domain.

## 7. Consequences and limits

Together with the ordinary Gauss/mass maps, (16) gives the spatial upgrade of the moving-form solution. The safe induction is first on spatial regularity and then in ascending time-jet order: the equation for u supplies its next spatial order using the previously known regularity of u_tt; the equation for a higher time jet uses lower time jets already improved, including their differentiated natural rows. This avoids assuming that every forcing lies in every power domain of one fixed operator.

The estimate is local to the fixed-rank positive principal neighborhood of the stationary product. It does not claim ellipticity across a changing geometric reduction, a singular kinetic metric, an uncontrolled large shift, or a loss of the complementary gauge gap. Nor does it prove a nonlinear no-loss estimate, an off-shell physical Ward inverse, or a compatible nonlinear smoothing theorem. Those are separate from the spatial regularity now established for this linearized reduced system.

Two previous shortcuts are specifically excluded. The pressure has not been removed with an interior-only projection: (8)–(11) retain its ordinary gauge Green boundary maps. The boundary sigma has not been equated to a bulk trace: its independent H^(s+2) regularity is essential to the compact half-derivative coupling argument.
