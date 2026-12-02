# Foundation step 2: compact reduction and common causal propagation

7 September 2026. Continuation of [the configuration construction](FOUNDATION_CONFIGURATION_2026-09-07.md), with scope fixed in [the registration](FOUNDATION_PROPAGATION_2026-09-07_REGISTRATION.md). This is subsequent to the last monolith build. It is not Gate 762, a derivation of the graph from the metric, or completion of the interacting quantum theory.

**Result.** There is an exact way to remove the unused Cartan reduction in the selected carrier-only branch, and a concrete Lorentzian propagation prescription for the existing graph on fixed product backgrounds. These are explicit physical selections with proved consequences. The noncommuting boundary kinetic matrices introduce derivative couplings once promoted to scalar fields; their omission would change the action and, without the norm correction, spoil probability conservation. General moving domains and the coupled gravitational constraints remain substantive work.

The detailed proofs are in the [reduction note](FOUNDATION_PROPAGATION_REDUCTION_2026-09-07.md), [causal graph note](FOUNDATION_PROPAGATION_CAUSAL_2026-09-07.md), and [physical-reduction/phase audit](FOUNDATION_PROPAGATION_OBSTRUCTIONS_2026-09-07.md). Sections 3–4 below supply an additional action derivation and exact counterexamples.

## 1. The selected minimal branch and its exact reduction

Take the step-1 graph configurations, including the dynamical spacetime metric g, spin/global bundle data, the independent edge connections, junction sigma, 312-coordinate coefficient chart c, radius b, selected relative PQ connection/messenger, and odd fermion fields. Omit R from the physical objects. Keep the carrier condition

\[
 \rho_2 c_1(\det F)=0
\]

on the stated globally hyperbolic spin topology. The proof that this matches the induced metric compact carrier is independent of the reduction. Specified extra spin lifts, relative topology and endpoint trivializations remain data, with their existing compatibility conditions.

This is the candidate selected for the next action step. Every physical action, operator/domain, coupling and eventual quantum datum must be defined on this reduced configuration groupoid C_0. In particular the optional weighted Bott module and physical R-gradient terms are absent. No new observer or noncompact gauge connection is introduced.

One can still use R as presentation data. Define objects (q,R) and set

\[
 \operatorname{Hom}_{C_{\rm pair}}((q,R),(q',R'))
       =\operatorname{Hom}_{C_0}(q,q').                         \tag{1}
\]

The forgetful functor is fully faithful by (1), and essentially surjective because each metric admits a compact reduction. It is therefore an equivalence. Relative to one positive/negative splitting, reductions are graphs of maps T from the negative four-plane to the positive six-plane with I−T†T>0. The smooth-section space is convex and contracts by T↦tT. Its 24 local coordinates can consequently be resolved by formal BRST contractible pairs, with no extra physical modes, under the local-complex hypotheses in the companion proof.

The new arrows in (1) are essential. The previous groupoid, whose old arrows distinguished reductions over fixed physical data, was not already equivalent to C_0. We are selecting a theory in which R has no physical role, not integrating out an R field from a previously fixed R-dependent action. Compact internal gauge transformations alone do not justify this change.

The retained geometric bridge consists of the metric/spin geometry, compact carrier type and topology restriction. It does not identify the independent gauge connection with the Levi-Civita connection or derive the internal graph, lengths, flavour targets, action coefficients or a vertical propagation law. This is a more precise conditional theory, with a deliberately limited claim about its metric origin.

## 2. Propagation uses the spacetime cone and the actual graph domains

The propagation construction uses g of signature (−,+,+,+), with a positive internal graph Hilbert space. It does not try to make the Lorentzian differential operator positive. The precise charged and neutral Hamiltonians, domain proofs, gauge/scalar partners and quadratic action are given in [the causal note](FOUNDATION_PROPAGATION_CAUSAL_2026-09-07.md).

On an ultrastatic product X=R×Sigma^3, take the existing self-adjoint augmented charged graph operator D_Gamma and its genuine grading chi, with {D_Gamma,chi}=0 on the invariant domain. With the self-adjoint spatial two-spin operator D_Sigma, the charged Hamiltonian is

\[
 H=D_\Gamma\otimes I-\chi\otimes D_\Sigma,
 \qquad H^2=D_\Gamma^2\otimes I+I\otimes D_\Sigma^2.       \tag{2}
\]

The product hypotheses matter: the internal coefficients and domain are independent of the base point here; the spatial and internal operators act on their separate factors. Spectral decomposition gives a self-adjoint H on the intersection domain and unitary Cauchy evolution. The corrected neutral sheet, grading and Real/Nambu structure must be used as supplied by the neutral-domain construction. Tensoring an extra Dirac copy onto that construction would alter the field count.

The conserved norm includes bulk integrals and every positive boundary kinetic term x†Kx. In an edge description the endpoint flux lost by the bulk is gained by those boundary states. A scalar cutoff on Sigma commutes with the internal operator, and the spatial Dirac commutator has norm bounded by the cutoff gradient. This gives propagation inside the base light cone. Graph nonlocality of a Wilson-holonomy potential does not enlarge that base cone when it enters as a controlled lower-order operator; it does prevent an automatic assertion of locality in graph distance.

The boson/Goldstone/ghost complex uses its actual partners A_0=d†d and A_1=dd†. Their linear wave equations share the same base principal cone, while their internal domains and statistics differ. A negative potential eigenvalue indicates a possible instability of the chosen background; it is not by itself a negative-norm kinetic mode. The causal note writes a common free, gauge-fixed quadratic action on this scope. It does not claim the full nonlinear gravitational action has thereby been selected.

The same note also completes a sourced Gaussian PQ propagation example. For explicitly aligned positive real endpoint sources and zero relative holonomy, with m,g_5P,L>0, its stationary messenger profile v obeys v''=m²v with the sourced endpoint derivatives. The coupled scalar operator on the fifth gauge component and messenger phase contains off-diagonal terms 2g_5P v', as well as the diagonal profile-dependent masses; its two coupled Robin conditions follow from the gauge-fixed action. The vector/ghost operator is −partial_y²+g_5P²v² with Dirichlet conditions. Direct differentiation proves the partner identity on its Dirichlet eigenfunction core.

There is a stronger result for this sourced block. With a=g_5P v and r=v'/v, its Robin quadratic form is

\[
 q_P=\int_0^L\big(|b_5'-a\pi|^2+
                    |\pi'-r\pi-ab_5|^2\big)dy
                         +[r|\pi|^2]_0^L.                \tag{2a}
\]

The endpoint term is nonnegative because r(0)<0<r(L). If q_P=0, pi vanishes at both endpoints and both squares vanish. Then (Re(b_5* pi)/v)'=g_5P(|b_5|²+|pi|²); integration forces the field to vanish. Compact resolvent therefore gives a strictly positive lowest eigenvalue for this coupled scalar block. This is an actual stability result on the declared Gaussian PQ branch, with no uniform numerical gap claimed. It does not establish general phase selection, the full coupled vacuum or the ultraviolet PQ-quality bound, and the uncoupled zero-source spectrum is not its replacement.

An ordinary spacetime Dirac field also has a positive solution-space inner product independent of Cauchy surface, by its conserved current and absence of boundary flux. This supplies a precise observer-free comparison without selecting a preferred vacuum or an invariant positive pointwise metric on the indefinite vertical fibre. The locally covariant Dirac construction and general causal PDE framework are developed respectively by [Sanders](https://arxiv.org/abs/0911.1304) and [Bär](https://arxiv.org/abs/1310.0738); the hybrid graph application additionally uses the domain and endpoint calculations above.

There is a nonstationary solvable subfamily as well. Under a common length scaling, with physical kinetic coefficients K=L Kbar, bulk masses M=L^-1 Mbar, fixed dimensionless bridges and the specified comoving metric/normalization, the internal operator becomes L(t)^-1 Dbar on one domain. The Hamiltonian is then

\[
 H(t)=L(t)^{-1}\bar D_\Gamma-\chi D_\Sigma.                \tag{3}
\]

Its squared spatial/internal spectral blocks reduce evolution to finite-dimensional Hermitian ordinary differential equations in the compact product case. Their direct sum is unitary and preserves the fixed graph norm for positive regular L on finite time slabs. This proves a varying-radius example under its scaling assumptions. Holding dimensional masses or boundary K fixed while varying L gives a different family, and is not covered by this simplification.

## 3. The missing kinetic connection when c varies

The 312 coordinates include 17 positive Hermitian boundary kinetic matrices. Their status as fields, rather than fitted constants, requires differentiating their kinetic terms. This point is independent of observer elimination.

First fix a finite component block in a chosen field frame. Let K(t)=K(t)†>0 and let H(t)=H(t)† denote the matrix of a quadratic energy form, not the already-normalized graph generator. Select the symmetrized first-order action

\[
 L=\frac i2\big(\psi^\dagger K\dot\psi-
           \dot\psi^\dagger K\psi\big)-\psi^\dagger H\psi. \tag{4}
\]

It is understood as the polarized quadratic action for the odd field; the following linear equations also describe its complex one-particle amplitudes. Varying the adjoint field gives

\[
 iK\dot\psi=\left(H-\frac i2\dot K\right)\psi,
 \qquad
 \frac d{dt}(\psi^\dagger K\psi)=0.                     \tag{5}
\]

The second identity follows because the two time-derivative terms each cancel half of psi†Kdot psi. If the norm-correction term is omitted, the derivative is psi†Kdot psi, generally nonzero. For an augmented endpoint state, H psi is replaced by the Hermitian boundary form Bx plus its complementary trace source y; its remaining flux cancels the bulk Green form. Conservation applies to the total norm, not to each endpoint in isolation.

For a spacetime-varying K in a fixed internal frame, (5) gives the connection

\[
 \Omega_0=\frac12K^{-1}dK,\qquad
 dK=\Omega_0^\dagger K+K\Omega_0.                        \tag{6}
\]

Here d is the exterior derivative on the coefficient target, pulled back by c(x). Where the internal bundle already has a connection, use its covariant derivative of K and the corresponding total connection; (6) displays the new coefficient part in a fixed trivialization. Clifford matrices commute with these internal kinetic blocks. The spatial and time derivatives then arise from the same symmetrized covariant fermion action.

Canonical normalization is not obtained by treating K and dK as commuting. Write S=K^{1/2}, chi_c=S psi. Direct substitution into (5) gives

\[
 i\dot\chi_c=H_c\chi_c,\qquad
 H_c=S^{-1}HS^{-1}
       +\frac i2\big(\dot S S^{-1}-S^{-1}\dot S\big).     \tag{7}
\]

The commutator in parentheses is anti-Hermitian, so H_c is Hermitian. It vanishes for a commuting variation, but not for general motion through the Hermitian matrix chart. This term is fixed by the action (4); it is not a new numerical fit introduced by canonical normalization.

A fully exact witness is

\[
 S=\begin{pmatrix}2&1\\1&3\end{pmatrix},\quad
 \dot S=\begin{pmatrix}1&2\\2&-1\end{pmatrix},\quad
 H=\begin{pmatrix}3&1\\1&4\end{pmatrix}.
\]

Then Kdot=[[8,10],[10,−2]] and one half of the commutator in (7) is [[0,−2/5],[2/5,0]]. The naive uncorrected evolution changes the norm of an initial first basis vector at rate 8. The [checker](FOUNDATION_PROPAGATION_2026-09-07_CHECKS.py) verifies (5)–(7) as exact four-dimensional real matrix identities, including the noncommuting variable change.

There is also a new field-space consequence. With A=K^-1 dK, the Maurer–Cartan identity dA=−A∧A implies

\[
 F_{\Omega_0}=d\Omega_0+\Omega_0\wedge\Omega_0
       =-\frac14(K^{-1}dK)\wedge(K^{-1}dK).               \tag{8}
\]

In the canonical frame Omega_c=(S^-1 dS−dS S^-1)/2 and F_c=S F_Omega0 S^-1. In particular (8) is generally nonzero even though the positive-Hermitian matrix space is contractible. For the positive local chart S=I+x X+y Z, with X=[[0,1],[1,0]], Z=diag(1,−1), one finds at x=y=0

\[
 F_{xy}=-[X,Z]=\begin{pmatrix}0&2\\-2&0\end{pmatrix}.    \tag{9}
\]

This is an allowed two-coordinate slice of a three-family kinetic block, by adjoining a spectator component. It lies locally in the existing K=exp(Hermitian) chart. A time-dependent path alone has no two-form curvature, but c(x) varying in multiple spacetime directions can pull back (9). No claim about its value in the actual vacuum follows from this witness.

Positivity does not uniquely select a connection. Every Omega=Omega_0+C with C†K+KC=0 is also metric compatible. For example Omega_flat=S^-1 dS is compatible and flat, with zero connection in the canonical frame. Replacing (6) by it changes the derivative interaction in (4); it is not a coordinate change of that already-selected action. A frame change must transform the action and connection together. Thus the next full action must state its coefficient-space fermion connection. This note selects the symmetrized reference action (4) as the minimal candidate, and derives its consequences, while keeping possible additional allowed current couplings explicit.

For later traces the full covariant expression can also be specified. Let A be an anti-Hermitian reference internal connection, D_A K=dK+[A,K], F_A=dA+A∧A, and omega=K^-1 D_A K. For the selected total connection Omega_tot=A+omega/2,

\[
 F_{\rm tot}=\tfrac12(F_A+K^{-1}F_AK)-\tfrac14\omega\wedge\omega.
                                                               \tag{9a}
\]

Indeed D_A omega=−omega∧omega+K^-1 F_A K−F_A, from D_A²K=[F_A,K]. Substitution gives (9a); the canonical curvature is S F_tot S^-1. A commuting spacetime spin connection contributes its usual curvature. This formula fixes the connection part of the future Hessian/trace calculation for this action, including noncommuting coefficient motion. It does not compute its other endomorphisms, mixed-domain terms or finite counterterms. Constant-c traces cannot specify these varying-c terms. This is an additional action obligation, not a new independent flavour gauge symmetry or a predicted mixing matrix.

## 4. Matrix normalization is not a moving-domain theorem

In the augmented graph domain, boundary coordinates satisfy v=trace(psi). Multiplying only v by K^{1/2} changes this relation. A norm isometry of the ambient Hilbert space therefore need not identify domains of the unbounded operator. A complete transport must act on the bulk fields, endpoint states, source/complementary maps, grading and neutral reality together.

A useful local finite-dimensional identity is available. For a differentiable orthogonal projector P(t), put

\[
 C_P=[\dot P,P],\qquad \dot U=C_P U,\qquad U(0)=I.
                                                               \tag{10}
\]

Differentiating P²=P gives P Pdot P=0. Consequently C_P†=−C_P and [C_P,P]=Pdot. Hence U is unitary and P(t)=U(t)P(0)U(t)†. If this transport extends to the full graph trace domain with appropriate Sobolev regularity, writing psi=U chi adds

\[
 H_{\rm fixed}=U^\dagger H U-iU^\dagger\dot U.            \tag{11}
\]

Neither the extension nor its required bounds follow merely from (10). For moving lengths there are also bulk density and differential terms. Equations (5), (7) and (11) account for different parts of a combined transport and must be composed without double counting.

Local transport is not automatically identity around loops. Set P(theta)=Rot(theta) diag(1,0) Rot(theta)^T, 0≤theta≤pi. Formula (10) gives U(theta)=Rot(theta); P(pi)=P(0), while U(pi)=−I. The transported real line returns with a sign. This example diagnoses the gap between a local projector transport and a globally trivial phase convention. It does not establish an anomaly of the physical graph, whose actual representations and phase data still have to be tested.

The causal note supplies the exact fixed-domain and common-scale families. For unrestricted c(x), b(x), sigma(x), gauge backgrounds and interactions, the remaining task is to construct compatible transports or an equivalent hyperbolic boundary formulation, establish the required regularity/energy bounds, and prove the actual initial-boundary value problem. Pointwise self-adjoint frozen operators do not alone prove that result.

## 5. A physical reduction is a different, constrained model

The [independent audit](FOUNDATION_PROPAGATION_OBSTRUCTIONS_2026-09-07.md) tested the alternative in which R has an actual kinetic term. On the Cartan target the positive metric can be normalized as

\[
 h_R(U,V)=-\tfrac18\operatorname{Tr}(UV),\qquad
 S_R=-\tfrac{f_R^2}{2}\int\sqrt{-g}\,g^{\mu\nu}
                  h_R(\nabla_\mu R,\nabla_\nu R).        \tag{12}
\]

For the observer subfamily R=R_n derived in step 1, its pullback is exactly h_R(delta R,delta R)=6 g(delta n,delta n). Coupling (12) to M² R(g)/2 therefore yields the c1-only unit-vector example with c1=6 f_R²/M². Its transverse-traceless graviton quadratic term is

\[
 L_{TT}^{(2)}=\frac{M^2}{8}
   \big[(1-c_1)(\dot h_{ij})^2-(\partial_kh_{ij})^2\big].\tag{13}
\]

Thus c1>1 gives a tensor ghost despite positivity of the fixed-metric Cartan target. Even 0<c1<1 changes the tensor speed relative to minimally coupled matter to c_T²=1/(1−c1). These statements follow directly from the displayed quadratic action; the general unit-vector theory and its other mode conditions are discussed by [Jacobson](https://arxiv.org/abs/0801.1547). They do not exclude every physical-R completion, but show why fixed-metric positivity is insufficient to establish a healthy coupled theory or a common physical cone.

The 9 entries of the observer pullback metric are independently checked in the exact ten-dimensional symmetric-tensor representation. No physical-R term from (12) is included in the minimal branch of section 1. Likewise a localization depending on R is not removed there by a unique zero mode: varying Gaussian width/centre produces heavy thresholds and nonzero complement-derivative terms even when its Berry connection vanishes.

## 6. What phase independence establishes, and the next action problem

If a regulated graph determinant/Pfaffian line with connection exists on C_0, its pullback to (1) has identity transport in the R direction, zero vertical/mixed curvature and no vertical holonomy. The same applies to endpoint phase normalizations and relative PQ data. Omitting R leaves the PQ winding sectors and the existing graph anomaly classes unchanged. It does not supply a trivialization of a nontrivial graph anomaly line, an everywhere nonzero determinant, a regulator or a quantum measure. There is no independent R-volume integral to normalize in the reduced presentation.

The coefficient-space curvature in section 3 belongs to C_0 and survives this elimination. It concerns motion of physical coefficient fields, not the discarded R presentations.

The [36/36 exact checks](FOUNDATION_PROPAGATION_2026-09-07_RESULT.json) test the matrix connection, canonical normalization, nonzero target and covariant total curvature, projector transport and observer-Cartan pullback. They are algebraic verification; general category equivalence, continuum propagation and the explicit failure cases rely on the written proofs and independent reviews.

The next common-action work is now constrained enough to execute:

1. Assemble the R-independent Lorentzian action with the actual graph source maps, symmetrized varying-K terms, coefficient/radius kinetic metric, junction sigma and selected PQ sector. State which dimensional quantities are held fixed. Derive every natural boundary equation from that action.
2. Construct its gauge and diffeomorphism constraints and the full moving interacting domain; extend the solved product/common-scale propagation to the required background class. Check the coupled scalar/graviton kinetic form rather than only individual positive targets.
3. Match the same action's scalar/gravity coefficients and total connection curvature, including (8), and formulate its causal quantum EFT with the actual global phase/regulator data. A UV completion and observed vacuum remain further requirements.

These steps preserve the distinction between an explicit viable candidate, quantities derived within that candidate, and claims of metric uniqueness or predictive selection that have not been established.
