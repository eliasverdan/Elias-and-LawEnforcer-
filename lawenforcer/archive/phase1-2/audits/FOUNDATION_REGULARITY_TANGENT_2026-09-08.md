# Ordinary Gauss regularity, the reduced kinetic inverse, and moving tangent reconstruction

Date: 2026-09-08. New successor; earlier artifacts are unchanged. The action is the selected classical two-derivative S2, in the positive Einstein-frame branch. This note does not impose the independent higher-curvature EFT terms as exact evolution equations.

The all-order statements below are ordinary Sobolev statements on the finite cylinders and their independent endpoint fields. They are not definitions by powers of an unknown graph operator. Sections 1–5 prove the Gauss, kinetic, gyroscopic and mixed-source maps. Section 6 combines these with the proved joint stiffness estimate in [the companion elliptic note](FOUNDATION_REGULARITY_ELLIPTIC_2026-09-08.md) to upgrade the already constructed time-smooth variational solution. Section 7 states the resulting moving-body BT and its compatibility and locality restrictions.

## 1. Spaces, endpoints and the finite gauge complement

Fix the compact base slice Sigma=T3, the finite graph cylinders Sigma x I_e, and a compact time interval on which an admitted smooth bosonic body stays in the fixed positive principal-coefficient neighborhood specified in the companion elliptic note. The principal bulk and boundary matrices are sufficiently close to the stationary product to retain its normalized complementing margin; this neighborhood is fixed independently of derivative order. The lengths remain positive; the lapse is positive and the time coordinate is uniformly timelike. Constants may depend on the shortest edge and on finitely many smooth body norms at the order in question. No large-W uniformity is claimed.

Let X^m denote bulk H^m on every cylinder, together with H^m on Sigma for each **independent** sigma coordinate and the prescribed bulk/endpoint matter components. The coefficient/radion and metric block uses H^m(Sigma). Here m is a nonnegative integer. The fixed geometric value restrictions are understood whenever their traces are defined. Let H0 be the closed weak reference Coulomb slice in X^0 and V=H0 intersect X^1. The joint normal/sigma row belongs to V:

\[
 P_{\rm allow}(n\rho a_r+C_0^*\chi)=0 .                 \tag{1}
\]

It must not be replaced by a_r=0 with an independently unconstrained chi. The relative PQ gauge parameter has zero endpoint values, rather than the junction Robin domain. Smooth full-carrier charts keep the geometric allowed/forbidden subbundles fixed. There is no interface at which a Dirichlet region changes into a Robin region inside one endpoint manifold: the split is by smooth fixed-rank bundle projectors.

Use the fixed reference kinetic inner product for all adjoints in this note. Let R0 be the reference infinitesimal gauge map and W its H^1 parameter space restricted to the orthogonal complement of the nine generic reference stabilizers. All occurrences of R and R0 below have this same finite-dimensional restriction. The full moving body can have a different stabilizer; no inverse on its unprojected kernel is asserted. The nine remaining Gauss equations are retained separately. The relative PQ block is included with its own Dirichlet parameter space.

R has one bulk derivative of its parameter, smooth zero-order gauge/matter coefficients, and a zero-order independent sigma action on the allowed endpoint value. Therefore

\[
 R:H^{m+1}_{\rm gauge}\longrightarrow X^m .             \tag{2}
\]

The sigma part actually has H^{m+1/2} regularity, which is more than X^m asks for. This gain will be used; it is not a statement that arbitrary bulk H^m vectors possess H^m endpoint traces.

## 2. The ordinary Robin/relative estimates and both cross inverses

Put G=M_full, the smooth uniformly positive mechanical kinetic multiplier on the full augmented X^0 space. The three weak gauge operators needed below are

\[
 L=R^*GR,\qquad C=R_0^*R,\qquad C^*=R^*R_0 .           \tag{3}
\]

Their stars include the endpoint pairing, not merely a bulk divergence. The principal interior part of L is a positive second-order gauge Laplacian. Its allowed boundary row has the ordinary conormal principal part and a zero-order sigma moment-map term. C and C* are small elliptic perturbations of R0*R0 on the chosen complement. The relative PQ row is Dirichlet. Smooth zeroth-order matter terms and the finite complement projection do not alter the principal boundary symbol.

For clarity, the elementary estimate used for any of (3) is, for m>=1,

\[
 \|\epsilon\|_{H^{m+1}}
 \le C_m\big(\|f\|_{H^{m-1}_{\rm bulk}}
       +\|h_N\|_{H^{m-1/2}_{\partial}}
       +\|h_D\|_{H^{m+1/2}_{\partial}}
       +\|\epsilon\|_{H^1}\big).                      \tag{4}
\]

The data must belong to the complement-compatible weak range; finite smooth corrections have the same bound. The weak coercive/invertible complement estimate controls the final H^1 term. Homogeneous Dirichlet values have h_D=0. An independent sigma contribution to h_N is added to the normal bulk trace, not inserted as a bulk delta function.

Here is why the ordinary boundary estimate applies. In a chart which trivializes the fixed projectors, the frozen highest boundary rows are Dirichlet on one subspace and scalar conormal on its complement. A decaying solution of the frozen positive Laplacian has conormal equal to a nonzero multiple of its boundary value; each homogeneous row therefore kills the appropriate decaying component. The lower moment-map matrix cannot change this principal complementing condition. Tangential difference quotients give the boundary H^1-to-H^2 gain with conormal data H^{1/2}; normal second derivatives follow from the positive interior normal coefficient. Commuting tangential derivatives repeats the same estimate with differentiated coefficients and boundary rows, while recovering higher normal derivatives from the interior equation. A finite cover, interpolation of lower derivatives and the weak complement inverse give (4) at every integer order. Smooth finite-rank projectors and lower matrices introduce only the displayed lower commutators. This is the ordinary elliptic argument, not an assertion of ordinary Robin regularity for the augmented physical stiffness.

For primary background on the local elliptic boundary estimate see [Agmon–Douglis–Nirenberg, II](https://doi.org/10.1002/cpa.3160170104). The distinction between weak conormal domains and boundary Poisson/Green terms can also be seen directly in [Grubb, sections 2–3](https://ems.press/content/serial-article-files/33460). The graph-specific principal rows and complement are checked above.

For v in X^m, m>=1, the weak functional R*Gv has bulk divergence in H^{m-1}, normal trace in H^{m-1/2}, and independent sigma value in H^m. Thus (4) gives

\[
 \|L^{-1}R^*Gv\|_{H^{m+1}}\le C_m\|v\|_{X^m}.         \tag{5}
\]

The same statement holds with the appropriate R/R0 and G omitted for C and C*. At m=0 one instead uses R:W to X^0 and the weak inverse W* to W. No normal trace of an arbitrary X^0 vector is taken. Combining this base case with (4) proves boundedness on all the integer scales needed here.

Every time derivative has the same scale mapping. In weak spaces (L^-1)'=-L^-1 L' L^-1. At higher orders differentiating a natural row gives h_N' minus the differentiated boundary operator applied to the already known epsilon. That datum lies in the conormal space in (4). Iteration proves smooth dependence between the displayed Sobolev spaces. Multiplication is not assumed to preserve a homogeneous natural operator domain. The same proof applies to C^-1 and (C*)^-1 and to their smooth parameter derivatives.

## 3. An explicit inverse of the reduced mass

Let P0 be the fixed X^0-orthogonal projection to H0, and J0 its inclusion. The mechanical transverse projection and reduced mass are

\[
 \Pi=I-RL^{-1}R^*G,\qquad
 M=J_0^*G\Pi J_0 .                                      \tag{6}
\]

The weak projection proof gives boundedness and uniform positivity of M on H0 near the reference. Equations (2)–(5) further give Pi:X^m to X^m, including all its time derivatives. The following formula proves the missing higher-order inverse statement without using a full physical stiffness estimate:

\[
 \boxed{\displaystyle
 M^{-1}=
 (I-RC^{-1}R_0^*)\,G^{-1}\,
 (I-R_0(C^*)^{-1}R^*)\big|_{H_0}.}                       \tag{7}
\]

To prove it, take f in H0. Write w=Pi u for the unknown u in H0. The reduced equation says Gw=f+R0 p, while transverse Gauss says R*Gw=0. Hence p=-(C*)^-1R*f. Next write u=w+Ra and impose R0*u=0, which gives a=-C^-1R0*w. These two equations give (7). Conversely the resulting w is G-orthogonal to R(W), the resulting u lies in H0, and Pi u=w, so its reduced equation is exactly Mu=f. All identities are weak identities, initially on smooth vectors and then by bounded extension.

The two parentheses in (7) are adjoints. Thus the formula also exhibits positivity, consistently with the angle between the fixed slice and the moving complementary gauge orbit. They are **cross** projections; substituting the positive Gauss inverse L^-1 for C^-1 in either factor generally gives a different operator.

Each factor in (7) preserves X^m by (4)–(5) and smooth multiplication. Consequently, for every m,j>=0,

\[
 \|\partial_t^j M^{\pm1}v\|_{X^m}
       \le C_{m,j}\|v\|_{X^m},\qquad v\in H_0\cap X^m.
                                                               \tag{8}
\]

The fixed reference projection P0 has the same property. Since the result remains in H0, its X^1 membership includes the joint row (1). This does not say M preserves the moving stiffness operator domain; only the fixed component/form scales are being preserved.

There is an essential-row check behind this conclusion. In the actual S2 mechanical Hessian, base-tangential gauge velocities mix through the positive base spatial metric but their multiplier is scalar in the gauge representation. Radial gauge velocity is a separate block because there is no base–graph-normal shift. Independent sigma, messenger and neutral base-scalar velocities have their own positive blocks. Thus G and G^-1 preserve the endpoint allowed/forbidden internal subbundles and the relative PQ tangential zero-value row. They do **not** generally preserve (1). Gauge derivatives R and R0 preserve the geometric value restrictions because allowed parameters and the endpoint body connection lie in the specified endpoint subalgebra. The final cross projection in (7) restores (1) in the weak sense, and hence in the classical trace sense at X^1. This verifies the actual coefficient maps; an arbitrary positive multiplier mixing forbidden tangential and free normal components would require a different construction. The mixed topological term has zero velocity Hessian and changes none of these statements.

## 4. Gyroscopic terms, pressure and temporal reconstruction

The positive Gauss inverse L^-1 solves for the complementary temporal gauge variable in the reduced action. The cross inverse C^-1 solves a different problem: reconstructing a temporal potential from a given physical velocity while keeping the reference configuration slice fixed. They agree only at special backgrounds. For a known physical velocity w,

\[
 C A_0=-R_0^*w+g_{\rm slice},\qquad P_{\rm stab}A_0=0 . \tag{9}
\]

The optional source is the prescribed affine derivative of the chosen slice row; it is zero for the fixed homogeneous slice. Formula (4) gives A0 in H^{m+1} from w in X^m and the corresponding affine package. Substitution gives the coordinate velocity in X^m. Source Ward identities and the finite residual Gauss equations make (9) consistent with the positive Gauss equation on a physical solution. Solving (9) alone is not proof of Gauss.

Split the non-velocity Gauss source as J=J1+J2. J1 contains the zero-shift weak first-order bulk terms and zero-order boundary moment-map terms. Their bulk derivative can be placed on the gauge test parameter; the mixed colour/PQ boundary term vanishes by the relative PQ endpoint condition. For these terms, u in X^m produces the interior/conormal package in (5), and R L^-1 J1 preserves X^m. The actual zero-shift sigma kinetic density contains no spatial derivative of chi multiplying alpha. The unreduced mixed topological Euler–Lagrange contribution is first order and has zero velocity Hessian.

At nonzero base shift, J2 includes the terms integral J^{ab} partial_a q partial_b epsilon and the shift-induced tangential derivative of chi in the boundary source. It is not an order-zero perturbation after Gauss elimination. From q in X^{m+1}, the ordinary gauge equation has bulk H^{m-1} and conormal H^{m-1/2}, so L^-1 J2 q is in H^{m+1} and R L^-1 J2 q is in X^m. The quadratic J2*L^-1J2 contributes to the stiffness principal part, as retained in the companion elliptic proof. Smallness of this shift contribution belongs to its fixed principal neighborhood, not to a compact lower-order argument.

The sign of the eliminated auxiliary field is fixed by the action. If its quadratic terms are one half m(v,v)-m(v,R alpha)+one half l(alpha,alpha)+n(q,v)+j(q,alpha)-one half k0(q,q), with j(q,alpha)=<Jq,alpha>, then L alpha=R*Gv-Jq. Completing that square adds the stiffness J*L^-1J to K0 and contributes a velocity-position cross term. Thus the positive stiffness auxiliary eta=L^-1Jq is **minus** the physical temporal alpha at zero velocity. This distinction persists in the affine reconstruction; the common letter for a pressure or a temporal potential must not erase it.

A smooth base shift acts by one tangential derivative. For the adjoint estimate use the combined shift kinetic density, rather than treating each boundary term of J2 separately. The complementary gauge-exact term in the covariant Cartan formula can be absorbed in the temporal potential; its reference-stabilizer part remains a finite-rank smooth lower term. The remaining principal velocity is v-T_beta q, where T_beta is a tangential base transport on every bulk and independent sigma component. The eliminated kinetic square is one half ||Pi(v-T_beta q)||_G^2. Hence its reduced principal cross operator and adjoint are -J0*G Pi T_beta J0 and -J0*T_beta*Pi*GJ0, with J0 the inclusion in (6). There is no graph-normal transport, and all coefficient derivatives and connection/chart corrections have lower order. The all-order Pi and adjoint maps therefore bound both cross operators X^{m+1} to X^m. Their skew part gives D; the time derivative of their symmetric part is a first-order stiffness term, which is lower than the second-order principal stiffness. The remaining zero-shift cross terms and their adjoints follow from the same full local variational pairing and ordinary Gauss maps. Thus the resulting maps obey

\[
 D:X^{m+1}\cap H_0\longrightarrow X^m\cap H_0,
 \quad B:X^m\cap H_0\longrightarrow X^m\cap H_0 .        \tag{10}
\]

Here D is skew in the reference H pairing on V, and B includes bounded lower damping/connection terms. A fixed smooth time-dependent chart contributes maps of the same order. The adjoint estimates follow either by the reversed explicit elliptic composition or by applying (4) to the adjoint cross problem; H boundedness alone would not prove them.

Spatial pressure is the multiplier enforcing the Coulomb slice in the physical stiffness equation. Its higher estimate belongs to the joint saddle problem in section 6, distinct from the ordinary temporal potential estimate (9). Once that estimate gives pressure in H^{m+1}, all its time derivatives are reconstructed by the same differentiated saddle equations, with finite complement normalization. No boundary pressure is replaced by a distributional coefficient or discarded.

## 5. Coupled metric/radius/coefficient sources preserve the elliptic scale

Use the actual physical currents of [the smooth gravity note](FOUNDATION_SMOOTH_GRAVITY_2026-09-08.md):

\[
 p_\mu=(g_{5,e}^{2}\lambda_e b)^{-1}F_{r\mu},\qquad
 S=(\lambda_e b)^{-1}D_rQ .                              \tag{11}
\]

The lower-index gauge/sigma and fixed-source messenger boundary equations have no extra independent delta-g or delta-b term in these variables. Their dependence is retained in delta p and delta S. The gauge/sigma flux shares b^-1; the complex messenger flux has b^-2. The physical normal definitions remain part of the equations and recover the apparent coefficient terms in the original potentials.

Let z be the base metric/radion/coefficient perturbation and q the graph perturbation. The linearized matter action gives spatial cross forms of type

\[
 \int_{\Sigma\times I}z\,A_{\rm body}\partial q,
 \quad \int_{\Sigma}z\,B_{\rm body}\gamma q,
 \quad \int_{\Sigma}z\,C_{\rm body}\partial\chi.          \tag{12}
\]

All coefficients are smooth prescribed body fields. For z in H^r(Sigma), r>=1, the graph forcing derived from (12) has interior and independent-sigma components in H^{r-1}, and ordinary conormal component in H^r, stronger than the H^{r-1/2} needed for one spatial gain. Conversely its base adjoint maps q in X^r to H^{r-1}(Sigma). Bulk integrals are bounded because the intervals are finite; potential traces lie in H^{r-1/2}, and the independent sigma derivative lies in H^{r-1}. These are component estimates, not estimates for a nonexistent strong trace on X^0.

At energy order this is exactly B0:H_base to V_graph* with B0*:V_graph to H_base. Add B0 and B0* to an auxiliary symmetric stiffness. The difference between the actual harmonic Einstein stress map and B0* is an allowed lower position map T:V to H, with higher version T:X^r to X^{r-1}. Smooth metric/scalar velocity couplings are bounded maps of the corresponding X^r/H^r velocity spaces. There is no second derivative of a metric perturbation hidden in matter stress: the matter action contains the metric as a coefficient, and the Einstein-frame scalar connection contributes only first perturbative derivatives about a prescribed smooth body.

The componentwise positive harmonic-wave symmetrizer is a PDE estimate. It is not positivity of the gravitational action Hessian. A uniformly timelike slicing gives a positive spatial base Laplacian in this auxiliary estimate. Thus the coupled base/graph spatial regularity follows from the graph estimate plus the ordinary base elliptic estimate, treating (12) as one-order-lower coupling. Eliminated Gauss terms retain their elliptic boundary compositions from sections 2–4.

## 6. Joint stiffness estimate and the correct time-jet bootstrap

The joint estimate required here, with s>=0, has the following data orders:

| Component of a spatial saddle equation | Data regularity for q in X^{s+2} |
| --- | --- |
| bulk differential equation | H^s on each cylinder |
| independent sigma equation | H^s on Sigma |
| ordinary natural conormal row | H^{s+1/2} at the appropriate endpoint |
| geometric Dirichlet row or joint value row (1) | H^{s+3/2} |
| inhomogeneous bulk Coulomb divergence, when allowed | H^{s+1} |
| pressure output | H^{s+1} on cylinders |

Only compatible combinations are admitted. In particular an independent sigma force is not counted as an ordinary conormal datum. Physical fixed-slice positions have homogeneous geometric, joint-value and divergence rows; affine natural forcing and independent sigma forcing remain present. A joint shifted elliptic lift, rather than independent incompatible endpoint lifts, handles such data.

Denote this package by Y^s. The needed estimate is

\[
 \|q\|_{X^{s+2}}+\|p_{\rm pressure}\|_{H^{s+1}}
 \le C_s\big(\|\mathcal F\|_{Y^s}+\|q\|_{X^1}\big).    \tag{13}
\]

It concerns the actual augmented reduced stiffness and its pressure, including its boundary Poisson/Green terms. Ordinary Gauss estimate (4) alone cannot establish (13). The [companion elliptic proof, sections 2–6](FOUNDATION_REGULARITY_ELLIPTIC_2026-09-08.md), proves it on the fixed principal neighborhood in section 1. It retains the stiffness auxiliary eta=L^-1Jq in H^{s+2}, independently of pressure in H^{s+1}. Its ordinary Robin affine source has bulk H^s and conormal H^{s+1/2}. The Stokes/ordinary-gauge boundary symbol is explicitly complementing, the independent sigma couplings gain half a derivative, and the shifted joint Fredholm problem is injective by its variational form. Strong surjectivity followed by weak uniqueness identifies the weak solution with the strong Sobolev solution. The homogeneous-divergence version suffices here; any displayed affine divergence/value package must first have the compatible joint lift stipulated by that proof.

Equation (13) holds smoothly along the admitted body. The already constructed variational solution obeys u in C-infinity(time;V) for the full auxiliary coupled system

\[
 M u_{tt}+(M_t+D+B)u_t+K(t)u+T u=F .                    \tag{14}
\]

All forcing components and initial corner data are smooth and compatible. Equations (8), (10), (12), (13) now give an explicit bootstrap to **ordinary spatial smoothness**, without imposing powers of one frozen operator domain.

Assume first every time derivative is continuous in X^r, r>=1. At time order zero, move the mass, gyro and lower terms to the right. Their interior/independent-boundary part is H^{r-1} or better. Natural affine rows have the corresponding regularity. Equation (13) with s=r-1 gives u in C(time;X^{r+1}) and pressure in C(time;H^r).

Next ascend the time-jet index j. Differentiation gives K(t)u^{(j)} plus terms K^{(ell)}(t)u^{(j-ell)}, ell>=1. In this inner induction each lower time jet has **already** gained X^{r+1}. Hence these second-order terms have interior H^{r-1}, and their differentiated conormal rows are H^{r-1/2}, exactly the data needed for (13). The highest mass term only uses u^{(j+2)} in the previously known X^r; the gyro term uses u^{(j+1)} in X^r. Pressure coefficient derivatives use lower pressure jets, already in H^r. Thus u^{(j)} gains X^{r+1} and its pressure gains H^r. Each fixed j requires only finitely many lower steps.

The stiffness auxiliary is included in the same induction: its lower time jets have X^{r+1} when a differentiated local saddle coefficient acts on them, and its new jet gains X^{r+1} together with q. This proves the induction for all j; then repeat r. Time continuity at each gained order follows by applying the same estimate to differences at two times, retaining the differentiated boundary operators. Since the argument also applies one time order higher, the improved distributional time derivative is the classical derivative in that Sobolev space. Therefore u, both distinct gauge auxiliaries and pressure are smooth in the ordinary spacetime component sense.

The actual natural row illustrates the essential point:

\[
 C_N(t)u^{(j)}
 =h_N^{(j)}-\sum_{\ell=1}^j{j\choose\ell}
                 C_N^{(\ell)}(t)u^{(j-\ell)} .          \tag{15}
\]

Setting the sum to zero would assign the wrong homogeneous domain to the time derivatives. The two-level induction uses its exact regularity instead. It also avoids the circular argument in which all differentiated stiffness terms are presumed to gain a derivative simultaneously.

## 7. Constraints and the scope of BT

The conclusion from (13) and the preceding construction is a smooth **forced tangent solver along a prescribed admitted smooth on-shell body** of S2 on the compact graph slab. All freely varying Einstein metric, b,c, gauge, independent sigma, relative PQ and messenger perturbations are retained. It uses the fixed finite complement convention, actual affine natural rows, full initial corner tower and the fixed positive principal chart. It gives uniqueness by the existing variational energy and continuous dependence in the smooth compatible-data topology: each output seminorm uses finitely many forcing/initial/body seminorms. Zero data and zero forcing on an initial subinterval give zero response there by uniqueness. This is not a spatial-support theorem for Coulomb coordinates, nor a tame estimate with one fixed high-body derivative threshold.

There is a concrete loss in the proof just given: one spatial gain can consume two additional time derivatives through M u_tt. Repeating it can therefore use a derivative shift growing with the requested spatial order. Finite-seminorm continuity in the smooth topology does not establish an estimate with one fixed shift m+mu for nonlinear tame iteration. A sharper anisotropic or jointly commuted estimate is a separate requirement.

For the physical tangent problem the imposed forcing must satisfy the full linearized gauge and diffeomorphism source identities, including endpoint actions and the declared topological current. Reconstruct the temporal potential by the positive Gauss equation and (9), and retain the finite residual Gauss conditions. The full linearized Noether identity then propagates those finite constraints and the other defining equations. The harmonic subsidiary becomes homogeneous after the entire matter/gauge tangent system is imposed; zero initial harmonic constraint and its normal derivative remain zero. These source and initial hypotheses are not consequences of (13).

No unrestricted nonlinear body solution is constructed here. No finite propagation statement for the nonlocal Coulomb coordinates, no strong endpoint-delta symplectic inverse, no uniform Grassmann-degree estimate and no quantum theorem follows from this regularity bootstrap. When the physical source identities and full initial superconstraints/corners hold, a moving-body BT furnished by this argument is the missing even solver in the finite-Grassmann induction; the separately proved inhomogeneous odd Dirac solver can then be used degree by degree.

In particular, this physical BT is stated on an on-shell body. Off shell the gauge identity differentiates to R_u* E'(u)h=-(D R_u*[h])E(u). The right side need not vanish. An off-shell Newton or regularized iteration must retain that defect and construct its corresponding gauge-fixed source/domain system; an on-shell Ward-compatible tangent theorem is not already such an iteration theorem.

## 8. Verification and application status

The public [stdlib exact checker](FOUNDATION_REGULARITY_2026-09-08_CHECKS.py) and [result JSON](FOUNDATION_REGULARITY_2026-09-08_RESULT.json) record **87/87 passing controls**, including eight expected negative detections. Rational matrices check (7), its parameter derivatives, the reduced temporal-Gauss Schur sign, symmetry and transverse Gauss. Exact sparse rational polynomials check the off-shell Ward defect, residual chart-Hessian term and moving conormal product rule. Additional rational controls check the decaying Stokes symbol, finite causal moments and the integer/half-integer Sobolev orders. The checker requires only Python's standard library and records its own SHA256. These checks test finite algebra and derivative bookkeeping. The application to moving-body BT uses the continuum proof in sections 1–7 and the companion elliptic/form proofs, with their stated compatibility and principal-chart hypotheses.
