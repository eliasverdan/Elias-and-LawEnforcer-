# Full hybrid gauge residue on the actual Wilson ray

7 September 2026. New unnumbered successor; registration predates computation. Earlier artifacts and the frozen Card are unchanged. This note treats the interacting compact boundary sigma completion on the pure Wilson ray, not an elementary Higgs replacement or an arbitrary free KK tower.

**Scope.** Fix the positive Card coefficients, ell_short/L=1/4 and ell_long/L=1 initially. These are family scale W0/W=1 in the earlier large-W notation; the short length ratio itself is 1/4. Set boundary sigma representative U_b=1, A_mu=0 and A5=theta(x)T/L in the long Spin(5) edge. The global connection/projector construction in `UNIFIED_GRAPH_HIGGS_2026-09-07.md` retains precisely this local matching ray. The result is the full gauge/bulk-scalar/boundary-Goldstone/ghost block of the supplied action. Dynamical coefficient fields, dressed fermions, PQ fields and general sigma backgrounds add further Hessian blocks.

## 1. The physical Hessian and the terms that constant pairing misses

Use the intrinsic bulk L2 metric with the actual positive rho and the invariant boundary sigma metric B. In orthonormal boundary coordinates the closed differential and its adjoint are those already constructed:

\[
 d_\theta f=(D_yf,C\gamma_Jf),\quad C^\dagger C=B,
 \qquad A0=d_\theta^\dagger d_\theta,\quad A1=d_\theta d_\theta^\dagger,
 \qquad V=\partial_\theta d_\theta=(\operatorname{ad}T,0).
 \tag{1}
\]

When whitening the bulk trace, replace C by C rho^(-1/2), so the Robin matrix is S=rho^(-1/2)B rho^(-1/2). The displayed B is the physical form after eliminating redundant shear coordinates, not the original normal-derivative action N. The literal action normalization is alpha=1; changing it is separate interaction matching.

The first-order domains are fixed. In particular, at a junction written in coordinates pointing into each edge, Dom d† requires −v+C†chi=0 on allowed traces. Original geometric Dirichlet test values impose no condition on the corresponding v value. Their derivative condition appears in Dom A1. No assertion that the squared A1 domain is independent of theta is required.

Let Pj=−partial_X^2+Aj(theta(x)). With background Feynman gauge, the full bosonic quadratic operator on H0 tensor R4 direct-sum H1 is

\[
 \mathcal H_B=
 \begin{pmatrix}
 P0\,\delta_{\mu\nu}&2(\partial_\mu\theta)V^\dagger\\
 2(\partial_\nu\theta)V&P1
 \end{pmatrix},\qquad \mathcal H_{\rm gh}=P0,
 \qquad \Gamma_G=\tfrac12\log\det\mathcal H_B-\log\det P0.
 \tag{2}
\]

The ghost is complex and has weight minus one. The off-diagonal factor two is the Yang–Mills curvature coupling: one contribution comes from commuting the background covariant derivative through the base derivative in the gauge-fixing cancellation, and the other from the second variation of the non-Abelian field strength about F_mu5=(partial_mu theta)T. In the bulk this is the usual −2 ad(F_MN) Hessian. Thus d(theta(x)) is not commuted through partial_mu without its derivative. The normalizations agree with the corrected V2 action.

Both diagonal and mixed seagulls are fixed by varying this action. At constant theta, A0'=V†d+d†V and A1'=Vd†+dV† as quadratic forms; A0''=2V†V and A1''=2VV†. Diagonal seagulls are external-momentum independent on this ray and drop out of the k² response, but remain in the k=0 Ward identity and potential. The exact off-shell Ward equation is S_,IJ R^J+S_,J R^J_,I=0. Dropping its second term off shell is invalid.

Here D_mu U_b=0, so the sigma target Jacobi term −R_target(eta,D_muU_b)D^muU_b vanishes, even if the chosen ray is not a solution of all coupled field equations. This does not discard that term on a general sigma background. Nonconstant coefficient fields, fermion dressing and the sigma-volume vertices are governed by the full action and its common measure, not by (2) alone.

## 2. Exact paired two-point formula

On a compact generic-angle region |sin theta|>=sigma>0, the photon in ker d and Wilson scalar in ker d† are fixed and annihilated by V and V†. This was checked directly in the actual adjoint algebra and proved in the preceding domain note. Colour and leptoquark factors are theta independent. Work on the active electroweak spaces. Their common gap is

\[
 \delta_\sigma=(8/\sigma+3/\sqrt2)^{-2}.
 \tag{3}
\]

All enhancement angles in pi Z are excluded from this fixed-gap statement. In paired bases d u_i=m_i v_i, write lambda_i=m_i² and v_ij=<v_i,V u_j>. Then

\[
 (A0')_{ij}=m_i v_{ij}+m_j\overline{v_{ji}},\qquad
 (A1')_{ij}=m_j v_{ij}+m_i\overline{v_{ji}}.
 \tag{4}
\]

Take theta=theta0+epsilon cos(k x1), with dimensionless external momentum k. Gamma's epsilon²k² coefficient is zeta/4. For one real scalar A0 determinant, a common proper-time lower cutoff tau gives

\[
 \zeta_{0,\tau}=\frac1{32\pi^2}\sum_{ij}|(A0')_{ij}|^2
 \int_0^1dx\,x(1-x)\frac{e^{-\tau D_{ij}(x)}}{D_{ij}(x)},
 \qquad D_{ij}(x)=x\lambda_i+(1-x)\lambda_j.
 \tag{5}
\]

This is the actual A0 scalar-Laplacian building block, not an assertion that the physical A1 partner has the same varying response. Define

\[
 T(t,x)=\operatorname{Tr}_{H1}
 [e^{-xtA1}V e^{-(1-x)tA0}V^\dagger].
\]

The complete answer from (2), including the scalar discrepancy and the curvature mixing, is

\[
 \boxed{\displaystyle
 \zeta_{G,\tau}=3\zeta_{0,\tau}
 -\frac1{16\pi^2}\int_\tau^\infty\frac{dt}{t}
                          \int_0^1dx\,(5-2x)T(t,x).}
 \tag{6}
\]

Proof: squared matrix elements in (4) differ by (lambda_j−lambda_i)(|v_ij|²−|v_ji|²). Symmetry of the scalar kernel doubles the directed term. Integrating by parts in x, using partial_x E1(tau D)=(lambda_j−lambda_i)e^(−tau D)/D, supplies weight −(1−2x)/(16pi²). The off-diagonal block in (2) supplies −4/(16pi²) times the same unweighted heat integral. Their sum is −(5−2x). Thus (6) retains the failure of d(x) to commute with base differentiation. Replacing the full answer by three scalar responses is a negative control, not an approximation justified by constant-background isospectrality.

## 3. Exact elimination of the dynamic boundary states

For Re p>0 the operator identity

\[
 (A1+p^2)^{-1}=p^{-2}[I-d(A0+p^2)^{-1}d^\dagger]
 \tag{7}
\]

holds on the full H1, including its kernel. More usefully, solve (A1+p²)(v,chi)=(f,0) directly. The finite boundary equation is p²chi−C gamma D_yv=0. Together with the domain relation −v+C†chi=0 at J this gives outward D_yv+p² S^+v=0 on Ran S. On ker S it gives Dirichlet values. Original geometric Dirichlet values of A0 become Neumann values for A1. Consequently the **bulk-to-bulk** reflection matrices are exactly

\[
 R_0(p)=(pI-S)(pI+S)^{-1},\qquad R_1(p)=-R_0(p),
 \tag{8}
\]

with the stated projector complements. All far reflection signs also reverse. Since S is positive semidefinite, both are contractions for Re p>0. Whitening by the actual rho is essential for that statement. In native short-edge coordinates there is a harmless unitary orientation change; the calculation uses coordinates directed away from J on both edges.

Equation (8) is a genuine localization of the bulk insertions in (6); it does not replace A1 by a fixed ordinary Robin operator. Its effective Robin coefficient is p² S^+, so derivatives with respect to p² must differentiate the full reflection matrix. For example the bulk part of R1² is minus the p² derivative of the full bulk Green kernel, not the square of that kernel integrated over bulk alone. Those derivatives retain propagation through the boundary Goldstone coordinates.

This approach uses resolvent rather than a heat-walk formula with energy-independent reflection. General matrix vertex resolvents and their asymptotics are treated in [Bolte, Egger and Rueckriemen](https://arxiv.org/abs/1406.1045). The present sign reversal and estimates follow from (1), (7) and elementary matrix propagation. No radial Higgs ultraviolet completion has been added.

## 4. A radial expression involving only computable bulk kernels

Put Rj(q)=(Aj+q²)^−1 and

\[
 T_{ab}(q)=\operatorname{Tr}_{H1}[R1^a V R0^b V^\dagger].
\]

An index zero means no resolvent on that side; V has bulk support. Define

\[
 \begin{split}
 z_0(q)&=\tfrac12\operatorname{Tr}(A0'R0 A0'R0^2)
       -\tfrac12q^2\operatorname{Tr}(A0'R0 A0'R0^3),\\
 z_G(q)&=3z_0(q)+\tfrac12[T_{20}-T_{02}
       -q^2(T_{30}-T_{03}+T_{12}-T_{21})]-4T_{11}.
 \end{split}
 \tag{9}
\]

Angular averaging in four external dimensions gives

\[
 \Delta\zeta_G(\theta,\theta_*)=
 \frac1{8\pi^2}\int_0^\infty dq\,q^3
                       [z_G(q;\theta)-z_G(q;\theta_*)].
 \tag{10}
\]

The scalar part of (9) follows by expanding R((p+k)²) and using average(p dot k)²=p²k²/4. Applying (4) to the difference of scalar parts gives the T20 through T21 terms; their algebra is equivalent to (6). Every quantity in (9) is a bulk Green kernel from (8), or its first two p² derivatives. In a constant-background gauge A5=0, A0'=−2 ad(T) partial_y on the long edge. This gauge transformation is fixed at theta0 while taking the perturbation, so it does not discard an x-dependent field-space connection.

For actual evaluation one may eliminate the short cap first. If the junction reflection has blocks R_ss,R_sl,R_ls,R_ll and a_s=e^(−2p ell_s), the effective long left reflection is

\[
 R_L=R_{ll}+R_{ls}a_s(I-R_{ss}a_s)^{-1}R_{sl}.
 \tag{11}
\]

The far reflection is the actual rotated N/D projector. Its partner and the effective left partner are both minus their A0 values. Two unknown outgoing amplitudes solve a 22-dimensional linear system with off-diagonal blocks −e^(−pL)R_L and −e^(−pL)R_F. Adding the free e^(−p|y−z|)/(2p) kernel gives the exact continuum Green function. The checker differentiates this complete system algebraically in p².

Spatial traces in (9) need not be discretized. Split y,z at the diagonal, write each kernel as five matrix coefficients times exponentials, and use

\[
 \phi_m(a)=\int_0^1y^m e^{ay}dy,\qquad
 \int_0^1dy\int_0^y dz\,e^{ay+bz}
     =[\phi_0(a+b)-\phi_0(a)]/b.
 \tag{12}
\]

The b=0 value is the continuous limit. The first two mass derivatives need only polynomial moments through degree two, computed by differentiating (12). The executable provides both these exact finite formulas and an independent split-triangle Gaussian transcription.

## 5. An explicit fixed-length ultraviolet bound

Here is a deliberately conservative absolute bound, so matrix cancellations are not assumed when summing paths. The full electroweak graph has 36 endpoint components. The Frobenius bound on each contractive global reflection matrix gives ||abs R||<=6. The inserted generator has ||V||<=1 and ||abs V||<=sqrt(11); it is supported on the long edge. Work in L=1 units and set

\[
 D=11,\quad h=6,\quad \ell_{\min}=\min(\ell_s,1),\quad
 c=(1-6e^{-3})^{-1},\quad
 A=4D^2hc,\quad B_*=8D^2(h+1)^2c^2.
 \tag{13}
\]

The expansion of the endpoint inverse in traversals converges absolutely for the range below. A trace word that visits only one long endpoint is independent of theta: conjugate by its endpoint-centred parallel transport, which commutes with the insertion ad(T). Every theta-dependent closed word must visit both long endpoints and therefore has total travel length at least two. For a word with n complete edge traversals, split its exponential decay into halves. One half gives e^(−r), where r is the least real part of its momentum parameters, and the other gives e^(−r n ell_min/2). Summing absolute matrix entries costs at most h per reflection. The source/end amplitudes have norms at most sqrt(2); the free term is bounded by the same estimate with h replaced by h+1. This proves the following bounds for the angle differences of the indicated traces on the complex discs |p_j−q|<=q/4:

More explicitly, a reflected one-kernel word with n complete traversals has absolute matrix norm at most h^(n+1)/|p| times its travel exponential: the two endpoint amplitudes cancel the free factor two in 1/(2p). A free or reflected kernel may jointly be bounded by (h+1)/|p| times the geometric series. A covariant first derivative changes this to h+1; multiplication by A0'=−2ad(T)D adds 2sqrt(D) in the absolute-entry bound. Therefore two undifferentiated kernels cost at most (h+1)^2/(|p1p0|), and the two differentiated A0' kernels cost at most 4D(h+1)^2, before the trace factor D and angle-difference factor two. These are the one- and two-kernel estimates used below; no bound on the absolute entries of R is replaced by its smaller operator norm.

\[
 \begin{array}{ll}
 |\Delta U_j(p)|\leq A q^{-1}e^{-3q/4},
   &U_j=\operatorname{Tr}(VV^\dagger R_j),\\
 |\Delta T_{11}(p_1,p_0)|\leq B_*q^{-2}e^{-3q/4},&\\
 |\Delta S(p_1,p_0)|\leq B_*e^{-3q/4},
   &S=\operatorname{Tr}(A0'R0(p_1)A0'R0(p_0)),
 \end{array}
 \quad q\geq8/\ell_{\min}.
 \tag{14}
\]

For U0, VV† is read as V†V on H0. To check the constants: each angle difference costs two; the trace and absolute generator norms cost D². One kernel contributes at most h/|p| and two at most (h+1)²/|p1 p0|. On the discs, |p_j|>=3q/4, conservatively bounded below by q/2. The path ratio is at most h exp(−3q ell_min/8)<=6e^(−3), yielding c for each resolvent series. The two A0' insertions multiply differentiated kernels by 2ad(T); a covariant spatial derivative removes the kernel's 1/p factor. These factors give exactly the generous constants in (13). The proof is unchanged for the opposite partner reflections in (8).

With r=p², Cauchy's estimates on radius q/4 give |partial_r F|<=2M/q² and |partial_r²F|<=9M/q⁴ when |F|<=M on the disc. Apply these to Uj, T11 with independent parameters, and S. Substitution in (9) yields

\[
 |\Delta z_G(q)|\leq
 \left[\frac{13A}{2q^3}+\frac{63B_*}{4q^2}\right]e^{-3q/4}.
 \tag{15}
\]

Thus for Q>=8/ell_min the **radial momentum** ultraviolet omission is at most

\[
 E_{\rm UV}(Q)=\frac{e^{-aQ}}{8\pi^2}
 \left[\frac{13A}{2a}+\frac{63B_*}{4}
                    \left(\frac Q a+\frac1{a^2}\right)\right],\qquad a=3/4.
 \tag{16}
\]

This is a computable continuum tail, including the boundary Goldstones. It is not the error of identifying a finite proper-time cutoff tau with Q^-2. Formula (6) specifies that other regulator; their finite local matching must be kept consistent. The path argument shows that the reference difference has no surviving local ultraviolet coefficient on this fixed commuting Wilson ray. Absolute convergence of the combined routed expression (10), together with a common local subtraction, defines its cutoff-independent relative coefficient. No separate hard cutoff is imposed on two differently shifted loop momenta. There is no assertion here of uniform cutoff control as ell_s tends to zero: both the threshold 8/ell_min and the short-edge path summation change.

## 6. Infrared control, matching and numerical scope

The generic-ray fixed kernels are inert. On the active spaces both spectra obey (3). Relaxing to Neumann intervals gives

\[
 H=36/\delta_\sigma+12.75/\sqrt{\delta_\sigma}
       \geq\operatorname{Tr}_{\rm active} A0^{-1}
       =\operatorname{Tr}_{\rm active} A1^{-1}.
\]

The form inequality ||R^(1/2) A0'R^(1/2)||_2²<=4Tr R, together with ||V||<=1, bounds each term in (9). For epsilon<=sqrt(delta_sigma), a common small-q omission obeys

\[
 E_{\rm IR}(\epsilon)\leq
          \frac{19H}{16\pi^2\delta_\sigma}\epsilon^4.
 \tag{17}
\]

This is a gap bound for the declared arc, not a deletion of physical light modes at an enhancement. Equations (16)–(17) prove that (10) exists. They do not prove positivity of its full kinetic metric or locate a pole.

A finite-band Gaussian quadrature has a separate computable analytic remainder. For a panel [a,b] centred at c0, put h0=c0²+delta_sigma. If 1.25(b−a)<=sqrt(h0), the Bernstein ellipse with parameter two lies inside the disc of radius sqrt(h0)/2 about c0. Every active eigenvalue then satisfies |lambda+p²|>=(lambda+c0²)/4. Set

\[
 H_c=36/(2c_0^2+\delta_\sigma)+12.75/\sqrt{2c_0^2+\delta_\sigma},
 \qquad M_c=\frac{8416(3/2)^3}{8\pi^2}H_c\sqrt{h_0}.
 \tag{17a}
\]

The absolute value of the analytic radial integrand in (10) on that ellipse is at most M_c. Indeed each resolvent costs at most four times its positive-real counterpart; the scalar terms in z0 are bounded by 1280 H_c/h0 and the hybrid correction by 368 H_c/h0. Three scalars plus that correction cost 4208 H_c/h0 per angle. Doubling for subtraction and multiplying by |p|³/(8pi²), with |p|<=3sqrt(h0)/2, gives (17a). An n-node Gauss rule on this panel therefore has exact-node error at most

\[
 E_{\rm Gauss}\leq8(b-a)M_c\,4^{-n}.
 \tag{17b}
\]

For completeness, expand in Chebyshev polynomials. Analyticity on the ellipse bounds each coefficient by 2M_c 2^(-k); the tail after degree 2n−1 has sup norm at most 4M_c 4^(-n). Both the integral and the positive-weight Gaussian rule have mass two on [-1,1]. Multiplication by the panel Jacobian gives (17b). This proves an analytic quadrature remainder for exact nodes and values; it does not by itself enclose floating node construction or matrix arithmetic.

For the numerical angles below one may use the rational lower bound sigma=9/10: sin(6/5)>=6/5−(6/5)^3/6=0.912>0.9, and sin(pi/2)=1. All reported final small-q and ellipse bounds use this conservative value.

A finite matching choice is now concrete:

\[
 \zeta_{G,R}(\theta)=\zeta_{G,R}(\theta_*)+
                                      \Delta\zeta_G(\theta,\theta_*).
 \tag{18}
\]

For a gauge-only diagnostic one may explicitly impose the reference value two. In the full programme the same reference belongs to the total matched coefficient: add the relative fermion, coefficient-scalar, PQ and other contributions once. Finite Wilson-line-dependent kinetic functions, or changes to local sigma/portal coefficients and their backgrounds, are additional matching data. The cancellation proved above assumes they are held fixed on the pure Wilson ray. General nonconstant U_b brings back the target-curvature and mixed vertices and requires a corresponding computation.

Two independent numerical realizations are supplied. The paired finite-element projection uses one fixed reference Hilbert space and is labelled as such; its cutoff values are not continuum values. The second uses the exact boundary Green function (11), mass-parameter jets and (12), so its remaining approximation is ordinary finite momentum quadrature and floating arithmetic. At theta=1.2 relative to theta_*=pi/2, with the literal lengths above, the continuum calculation gives approximately −0.00689442 for the full relative gauge residue; the three-scalar shortcut instead gives approximately −0.00033788. This sizable difference is a useful negative control.

For the exact-spatial-integration calculation on [0.001,40], with 24 Gaussian nodes on each of 14 adaptively split panels, the explicit analytic bounds are E_IR<=6.571e−8, E_UV<=9.926e−8 and E_Gauss<=5.045e−9. Their sum is below 1.701e−7. These are bounds on the analytic omissions and the exact-node rule, not a full numerical interval: floating nodes, weights, matrix inverses and arithmetic remain unenclosed. The displayed value is therefore a continuum numerical diagnostic with an explicit remaining arithmetic obligation; no certified physical residue or pole is inferred. With the additional gauge-only reference choice zeta_G,R(pi/2)=2, its matched display is approximately 1.9931056.

The companion JSON separates the finite identities, the analytic continuum proof and the numerical calculations. Independent review confirmed the paired identities, reflection signs, path constants, infrared bound and analytic quadrature remainder. Reproduce with the same-prefix Python script without arguments, with --continuum, and with --analytic-band; together these normally take less than two minutes on the supplied runtime. They respectively write the main checker/provenance JSON, the split-triangle continuum diagnostic and the exact-spatial analytic-band diagnostic. The main run passes 18 checks, including negative controls for omitting the spin vertex and replacing the gauge block by three scalars. The main JSON pins the script, this note, registration and frozen inputs by SHA-256.
