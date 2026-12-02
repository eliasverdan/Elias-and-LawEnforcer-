# Compatible smoothing, corner right inverses, and the remaining nonlinear estimate

Date: 2026-09-08. New independent successor; previous reports are unchanged. Scope is the selected leading two-derivative classical action S2 on the positive near-reference graph chart. No higher-curvature equation or general nonlinear existence theorem is added.

**Result.** There are explicit finite-order boundary-jet right inverses, finite Robin compatibility projectors, and smoothing operators which preserve the fixed geometric values, augmented reference Coulomb slice and zero initial jets. They avoid the false use of reference Robin heat smoothing on arbitrary smooth form-domain fields. A single Borel extension of a fixed compatible initial datum is legitimate. What remains is a uniform finite-loss inverse for the actual off-shell reduced nonlinear equation, with its natural boundary-source package and retained finite constraints. Smooth solvability of tangents along exact bodies is useful but is not that assertion.

The action and boundary rows are those of the foundation action and evolution reports. The fixed form space and variational tangent construction are in [FOUNDATION_SMOOTH_BOUNDARY_2026-09-08.md](FOUNDATION_SMOOTH_BOUNDARY_2026-09-08.md); ordinary Gauss estimates and the new component regularity bootstrap are in [FOUNDATION_REGULARITY_TANGENT_2026-09-08.md](FOUNDATION_REGULARITY_TANGENT_2026-09-08.md). The exact nonanalytic full-action Einstein–Maxwell subfamily and its constraint-preserving smoothing remain available in [FOUNDATION_SMOOTH_CONSTRAINTS_2026-09-08.md](FOUNDATION_SMOOTH_CONSTRAINTS_2026-09-08.md). They establish nonemptiness without proving density in the general corner-compatible set.

## 1. Three different kinds of restrictions

Use X^s for ordinary bulk H^s on the finite cylinders and independent boundary H^s for sigma and other endpoint variables. Work first on the reference T3 product chart; finite bundle charts give the same local estimates. The fixed reference gauge map is R0. Its weak Coulomb kernel H0 has the joint value row

\[
 P_{\rm allow}(n\rho a_r+C_0^*\chi)=0
 \quad\hbox{at J},\qquad
 P_{\rm allow}n\rho a_r=0\quad\hbox{at a far end}.
 \tag{1}
\]

Here chi is an independent sigma coordinate. Equation (1) and the forbidden tangential values are **value restrictions** on the augmented configuration. The Robin equation for a gauge parameter used in constructing a Coulomb projection is a different equation. The physical moving natural conormal equation obtained by varying the action is a third equation. The last belongs in the nonlinear equation and its source space; it need not be imposed on every smoothed intermediate configuration.

This distinction is essential even for a scalar. Let A_N be the Neumann Laplacian on [0,1], and u(r)=r. The function u is smooth and lies in the H1 form domain. Every exp(−epsilon A_N)u has zero normal derivative at the endpoints. It cannot converge to u in H2: the endpoint derivative trace is continuous on H2, whereas u'(0)=u'(1)=1. Thus reference natural-domain heat smoothing is not a valid arbitrary-high-Sobolev approximation of the form space. Its L2 or H1 convergence does not fix this defect.

## 2. An explicit finite boundary-jet right inverse

Let Lambda=(1−Delta_T3)^(1/2), let 0<delta<1/4, and choose chi in C-infinity([0,infinity)) equal to one near zero and supported in [0,2]. For smooth boundary g set

\[
 E_j^0g={r^j\over j!}\chi(r\Lambda/\delta)g,
 \qquad
 E_j^1g={(r-1)^j\over j!}\chi((1-r)\Lambda/\delta)g.
 \tag{2}
\]

These are tangential Fourier multipliers. Their collars are disjoint. At the indicated end, the kth coordinate normal derivative is delta_kj g, for every finite k; all jets at the other end vanish. For smooth g, differentiation and summation are justified by its rapid Fourier decay. A Fourier mode of tangential frequency lambda has collar width O(lambda^−1); its kth derivative has size O(lambda^(k−j)). Consequently, at every integer s>j+1/2,

\[
 \|E_j^e g\|_{H^s(T^3\times I)}
 \le C_{s,j,\delta}\|g\|_{H^{s-j-1/2}(T^3)}.
 \tag{3}
\]

Define Gamma_m u to be all endpoint jets of orders 0 through m and E_m to be the sum of (2). Then Gamma_m E_m=I, and

\[
 P_m=I-E_m\Gamma_m,\qquad P_m^2=P_m,
 \quad s>m+\tfrac12 .                                  \tag{4}
\]

This is a bounded projector in H^s onto the finite homogeneous jet space, with the trace spaces in (3). An affine projector sets any specified admissible finite jet vector. Smooth fixed bundle projectors can be handled in local trivializations, with lower chart terms included. Constants depend on the fixed finite jet order. Equations (2)–(4) are not a continuous all-order Borel right inverse on an unrestricted sequence of jets.

## 3. Actual finite Robin corner recursion and its scope

For a fixed scalar body, after lifting the fixed messenger source, write

\[
 u_{tt}=Tu+f,\qquad
 T=c\partial_r^2+\Delta_x-m^2,\quad c>0,
 \qquad B=\partial_r-\kappa .                           \tag{5}
\]

The sign and coefficient at each endpoint can be incorporated into B. The stationary messenger has the corresponding lifted Neumann case. With prescribed boundary time jets h_n, formal time jets satisfy

\[
 u_{n+2}=Tu_n+f_n,\qquad Bu_n=h_n .                    \tag{6}
\]

For constant c and kappa, the jth position compatibility row has principal normal part

\[
 BT^j u_0=c^j\partial_r^{2j+1}u_0+
     \hbox{terms of lower normal order},               \tag{7}
\]

and the velocity tower has the same form with u_1. The source jets and earlier boundary data enter only the known right hand side. Since c is bounded away from zero, solve successively for the odd normal jets 1,3,...,2N+1 while retaining the even jets. Apply E_(2j+1) to change the newly determined jet without changing earlier ones. This constructs the affine finite compatibility projector at any fixed N. If c,kappa and all forcing vanish from the commutators, the recursion is equivalently partial_r^(2j+1)u=kappa partial_r^(2j)u after the lower rows have been imposed.

For smooth prescribed coefficients, the same top normal coefficient is the product of positive normal wave coefficients; differentiating B and T supplies the lower terms. Finite tame estimates follow by the trace bound (3), division by that positive coefficient, and finite Sobolev product estimates. They use the derivatives actually present in the finite corner rows. Uniformity requires fixed N and a positive coefficient margin.

This proves a concrete part of the requested compatibility mechanism, including the fixed-source scalar subsystem. It does not prove a finite projector for the **full nonlinear** gauge–sigma–Einstein constraint/corner map. In that map, independent sigma acceleration, coupled natural rows, the complementary Gauss inverse and metric constraints enter the time recursion. One must identify the joint top-normal matrix and the finite cokernel before claiming the analogue of (7). Separate scalar Robin projectors cannot be multiplied together and presumed to preserve those coupled equations.

## 4. Spatial smoothing of the actual form/slice space

Here is a correction of the heat-smoothing failure in section 1 which does not require solving the full nonlinear corner map.

First extend a bulk field across each endpoint. Up to any chosen finite regularity ceiling m, use a finite reflection extension. Near r=0 it has the form

\[
 (Eu)(r)=\sum_{\ell=1}^{m+1}a_\ell u(-\ell r),
 \qquad r<0,\qquad
 \sum_{\ell=1}^{m+1}a_\ell(-\ell)^k=1
 \quad(0\le k\le m),                                  \tag{8}
\]

with a fixed outer cutoff and sufficiently short collar. The Vandermonde system is invertible. Matching these jets prevents distributional jumps, and E is bounded in each H^s up to the chosen ceiling. Apply a usual full-variable Fourier cutoff equal to one near zero, then restrict back to the cylinder. Smooth the independent boundary fields tangentially. This gives ordinary finite-grade smoothing and approximation estimates. The extension ceiling must cover the orders being used; it is not silently an all-grade operator.

Next let B0 q denote the fixed forbidden tangential value and joint allowed normal/sigma rows (1), omitting the bulk divergence. These disjoint rows have a zero-order trace right inverse E_B: keep the independent chi component fixed and correct the appropriate bulk value components by E_0, with n rho inverted on its allowed subspace. Thus

\[
 P_B=I-E_BB_0,
 \qquad B_0P_B=0,
 \qquad P_Bq=q\ \hbox{if }B_0q=0 .                   \tag{9}
\]

It is bounded on X^s for every fixed s>=1, using the H^(s−1/2) value trace and (3). It does not impose a physical first-derivative conormal row.

Finally use the fixed weak Coulomb projection

\[
 \mathcal C=I-R_0L_0^+R_0^*,\qquad L_0=R_0^*R_0,
 \tag{10}
\]

where the inverse is only on the complement of the nine reference stabilizers. The source R0* q annihilates that kernel by its definition. The parameter problem has the actual ordinary Robin/relative rows. From bulk H^s data it has divergence H^(s−1) and normal H^(s−1/2) data, hence its solution is H^(s+1). R0 of that solution has bulk H^s and independent sigma trace at least H^(s+1/2). This proves boundedness of C on X^s. The weak m=0 version uses no undefined endpoint trace. Allowed gauge maps preserve the geometric value restrictions. The image satisfies both the bulk weak divergence and its augmented row (1).

For q already in the reference slice, define

\[
 S_\epsilon^{\rm slice}q
   =\mathcal C P_B\,[\operatorname{restr}\,
              S_\epsilon^{\rm Fourier}Eq].            \tag{11}
\]

Because C P_B q=q on this slice, boundedness of the fixed projectors gives, at any fixed admissible finite grades,

\[
 \|S_\epsilon^{\rm slice}q\|_{X^{s+r}}
       \le C_{s,r}\epsilon^{-r}\|q\|_{X^s},\qquad
 \|(S_\epsilon^{\rm slice}-I)q\|_{X^s}
       \le C_{s,r}\epsilon^r\|q\|_{X^{s+r}} .          \tag{12}
\]

The same construction treats the relative PQ block with its Dirichlet parameter values. All projectors are the fixed reference ones. No inverse on a possibly changing moving stabilizer is used. A nonlinear sigma coordinate remains in its chosen local chart when the controlled low norm is small. The natural moving conormal residual is evaluated afterwards as part of the nonlinear equation; (11) does not claim to preserve it identically.

## 5. Causal smoothing preserves flat initial jets

Let u(t) be smooth with every time jet zero at t=0, valued in any of the fixed component spaces. Its extension by zero to t<0 is smooth. Fix an integer M and choose a smooth signed kernel rho_M supported in (1,2) satisfying

\[
 \int s^j\rho_M(s)\,ds=\delta_{j0},\qquad 0\le j<M.
 \tag{13}
\]

One explicit construction is rho_M=p_(M−1) rho_0 with rho_0 a positive smooth bump on (1,2). The moment Gram matrix is positive definite because the integral of the square of any nonzero polynomial against rho_0 is positive. It therefore determines p uniquely. Define

\[
 J_{\epsilon,M}u(t)
       =\int_1^2\rho_M(s)u(t-\epsilon s)\,ds .         \tag{14}
\]

This is identically zero for t<epsilon, uses only past values and commutes with time derivatives. For any Banach component norm X,

\[
 \|J_{\epsilon,M}u\|_{C^{k+r}X}
    \le C_{M,k,r}\epsilon^{-r}\|u\|_{C^kX},\qquad
 \|(J_{\epsilon,M}-I)u\|_{C^kX}
    \le C_{M,k,r}\epsilon^r\|u\|_{C^{k+r}X}
       \quad(0\le r\le M).                            \tag{15}
\]

The gain follows by integration by parts on the compact kernel, and approximation by Taylor expansion and (13) on the smooth zero extension. Compose (14) with the fixed spatial operator (11). The result preserves flat time jets and the reference slice and satisfies the corresponding finite mixed-grade estimates.

A single compact past kernel cannot have all positive moments zero. Otherwise its integral against every polynomial p would equal p(0); taking p_n(s)=(1−s/2)^n gives integral one, while its absolute value is at most ||rho||L1 times 2^−n on [1,2]. Thus M must cover a specified finite-loss iteration, or a separate all-grade smoothing scale must be supplied. The finite-grade statement (15) is constructive; it is not by itself the complete smoothing hypothesis of an arbitrarily chosen Frechet inverse theorem.

## 6. One fixed Borel extension is legitimate

For a fixed compatible smooth initial datum, compute its formal jets in the chosen fixed value/slice space and choose **one** smooth Borel extension U with those jets. Its equation and natural-boundary residuals are flat at t=0, because formal compatibility includes all those rows. Search for u=U+v with v flat. Smoothing v by (11), (14) preserves these fixed jets exactly. There is no reason to recompute a Borel extension at every Newton step.

There is nevertheless a useful warning about dependence on unrestricted jets. The scalar jet map J:C-infinity([0,T]) to R^N, with the product topology on sequences, has no continuous linear right inverse. Indeed continuity of such an S in the output C0 norm would bound that norm by finitely many input coordinates. Any unit jet beyond those coordinates would then be sent to the zero function, contradicting JS=I. A differentiable section whose derivative supplies a continuous linear right inverse is ruled out for the same reason. This argument says nothing against the existence of an extension for each fixed sequence; it also does not rule out every merely continuous nonlinear construction in other topologies.

Accordingly non-tameness of an unrestricted Borel section is **not** an obstruction to existence for each fixed compatible initial datum. Dependence should be obtained later from direct difference estimates, as it already was in the linear variational construction. If a nonlinear inverse theorem is used on the affine space U+flat, U is fixed coefficient data. Its finite low norms and the positive chart must still be controlled on a short time interval. Flatness alone does not supply the missing uniform inverse estimate.

## 7. Retain the finite constraints and the full source identities

The fixed complement construction has nine residual Gauss equations at the generic reference and four mean Einstein constraint conditions on the stationary flat T3 background. Projecting onto the elliptic ranges does not set those equations to zero. A full moving-kernel inverse is not uniformly available: in an SU(2) subalgebra, take constant A1=epsilon T1 and A2=epsilon T2. The covariant Laplacian on the formerly constant T3 direction has eigenvalue 2 epsilon^2 in orthonormal normalization. A source epsilon T3 requires response T3/(2 epsilon). This defeats a uniform inverse on the unprojected moving space, even though the fixed complementary inverse remains bounded.

The initial admissible set can be expressed without losing these equations as

\[
 \mathcal A_N=\{\hbox{initial fields and velocities}:\
   \mathcal G=0,\ \mathcal H=0,\ \mathcal M_i=0,
   \ \mathcal B_n=0\ (0\le n\le N)\}.                \tag{16}
\]

Here G includes the mechanical/canonical distinction and the mixed colour contribution to PQ Gauss; H and M_i are the actual Einstein constraints; B_n are the time-differentiated geometric and natural boundary equations. Formula (16) defines an honest finite compatibility space. Section 3 constructs a right inverse for its fixed scalar corner factor, not for the complete map in (16). At the stationary torus, nontrivial matter energy can obstruct a putative arbitrary small constrained variation through its second-order integrated constraint. The previously constructed expanding Einstein–Maxwell dual-pair family solves those constraints directly and is a valid nonempty sector, not a license to erase the cokernel for general data.

Physical inhomogeneous sources obey the complete weak gauge Ward identity, including boundary pairings. Schematically its boundary part relates normal bulk charge flux, tangential boundary-current divergence and the sigma torque. The mixed topological term is included in the canonical identity; relative PQ parameters have zero endpoint values. Metric forcing separately obeys the diffeomorphism source identity after the full matter equations. Arbitrary independent smoothing or orthogonal projection of all source components generally breaks these identities.

A constrained variational Galerkin scheme may retain the finite equations exactly if it retains the temporal multipliers and uses finite spaces invariant under the compact reference stabilizer, with the complete topological first-order action. Finite-dimensional Noether then applies. This is a useful construction principle. It is not yet a uniform high-order limit: the natural conormal equations are weakly projected, and the corner and trace bounds have to survive the limit. General source realization should either come from such an invariant reduced action or solve the full weak Ward package, rather than project each current separately.

## 8. The off-shell identity needed in a Newton argument

Let E(u) be the full variational equation map, including its boundary terms, and R_u the infinitesimal gauge map. Its off-shell identity is

\[
 R_u^*E(u)=0.
 \tag{17}
\]

Differentiation gives the exact relation

\[
 R_u^*E'(u)h
       =-(D R_u^*[h])E(u).                             \tag{18}
\]

At an exact body E(u)=0 this is the homogeneous linear Ward identity used in the physical tangent theorem. At an intermediate approximation it is different. Even the finite-dimensional invariant action S(u)=|u|^2/2 under planar rotations exhibits the distinction: R_u=(-u2,u1), E(u)=u, E'(u)h=h, and R_u dot h need not vanish. It is canceled by (D R_u[h]) dot u, not by setting each term to zero.

Thus an inverse of physical tangent equations proved only along exact solutions, on sources satisfying the homogeneous on-solution identity, is not automatically a right inverse for Newton's equation at every approximate u. This is not a no-go theorem. A legitimate route is to define an off-shell gauge-reduced equation, eliminate only the complementary temporal multiplier, include its actual affine natural source rows, and prove a right inverse on that reduced equation's own source space. The retained finite equations and gauge/harmonic subsidiaries must then be restored by the full identities when the limiting residual vanishes. Adding gauge fixing and simply importing a homogeneous Ward source condition is insufficient.

The same distinction applies to diffeomorphism identities. Residual-dependent terms are often lower order and can be estimated, but their cancellation or absorption has to be shown for the actual reduced operator. It is not implied by smooth on-solution BT.

## 9. Exact missing estimate and independent review of the new tangent bootstrap

The component regularity bootstrap in the tangent successor is consistent: at each spatial grade r, first gain one spatial derivative for time order zero, then ascend time order j, using the already improved lower time jets in K^(ell)u^(j−ell). The differentiated conormal row is

\[
 C_N(t)u^{(j)}=h_N^{(j)}-
      \sum_{\ell=1}^j {j\choose\ell}
           C_N^{(\ell)}(t)u^{(j-\ell)} .               \tag{19}
\]

The sum has the asserted ordinary trace regularity after that lower-jet induction. Omitting it would be an error. Subject to the companion joint elliptic estimate, this proves ordinary smoothness of the prescribed-body tangent, not merely membership in unknown operator powers.

However, that bootstrap can pay two additional time derivatives for each spatial gain. Smoothness and continuity with some finite collection of higher seminorms at every grade do not imply a fixed-loss tame estimate. A sufficient prospective estimate for a chosen reduced off-shell map F is of the form

\[
 F'(u)\mathcal R(u)g=g,
 \qquad
 \|\mathcal R(u)g\|_s
  \le C_s\{\|g\|_{s+\mu}
        +(1+\|u\|_{s+\nu})\|g\|_{s_0+\mu}\},        \tag{20}
\]

with fixed mu,nu independent of s, uniform on a positive low-norm neighborhood of a fixed U. The norms must include the actual half-order-shifted natural/value data, pressure normalization, initial flatness and residual finite constraint variables. One also needs compatible estimates for the nonlinear second derivative and, for the selected inverse theorem, the required dependence of R(u). Equation (20), rather than a generic statement that all orders are smooth, is the currently unproved quantitative step.

This is the role of the hypotheses in the primary frameworks [Secchi, *On the Nash–Moser iteration technique*, section 2](https://iris.unibs.it/retrieve/handle/11379/483535/46183/Nash-Moser-Secchi2.pdf) and [Hamilton, *The inverse function theorem of Nash and Moser*, Part III](https://www.ams.org/journals/bull/1982-07-01/S0273-0979-1982-15004-2/S0273-0979-1982-15004-2.pdf). They provide a framework, not a theorem about this graph. The finite-grade smoothing above repairs concrete approximation defects but does not establish all their hypotheses.

The remaining target is therefore bounded and specific: prove a uniform finite-loss right inverse for the complete reduced **off-shell** boundary equation and its retained finite constraints, or supply a direct nonlinear iteration with equally explicit uniform estimates. The compatibility/Borel issue by itself no longer justifies stopping before that analysis.

## 10. Verification and limits

The displayed constructions are analytic arguments. **48 independent exact rational controls passed** in an inline Python/Fraction execution: 21 reflection matching conditions through order five; 15 finite moment conditions through kernel order five; six Robin leading-normal coefficients; three off-shell Ward identity/negative controls; and three lifted-kernel inverse controls. They test the stated algebra; they cannot certify a Sobolev or Nash–Moser theorem. The moment algebra controls use exactly integrated polynomial moments on [1,2]. The actual smooth compact kernel's existence is separately proved using its positive moment Gram matrix, rather than replacing that kernel by the polynomial test weight.

No general compatible-data density theorem, full nonlinear corner projector, all-bundle gauge slice, full off-shell tame inverse, quantum anomaly statement or unrestricted nonlinear smooth existence theorem is asserted here. The explicit finite corrections and fixed-slice/flat smoothing are positive results. The missing bound (20), actual source realization and the unremoved finite constraints are the remaining proof obligations.
