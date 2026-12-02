# Branched far cap: a self-adjoint local domain with a derived tower

9 September 2026. Independent analytic audit. No numerical vacuum scan. This is a new graph and vertex domain at the physical G boundary; it preserves the historical transparent-interval and isolated-mediator results.

**Verdict.** The proposed selected-source Kirchhoff conditions define a genuinely local, self-adjoint Dirac operator with a positive Hilbert norm. N identical terminal branches give exactly K(p)=N tanh(p delta)/p and its positive half-integer pole expansion. For N>=2 this can exceed the response bound of one transparent collar. The construction therefore leaves the earlier one-interval scalar-transfer theorem honestly: it changes topology, vertex transmission and physical tower content. It does not prove a broken vacuum. Equal unit transmission at the branching vertex, identical branch data, a common internal action and absence of extra boundary terms are substantive prescribed restrictions, not consequences of G or permutation symmetry alone.

## 1. Graph, field content and orientation

Let the H core be [0,T], oriented from the short G_s endpoint toward a physical vertex v at T. Attach N branches [0,delta], each oriented from v to a distinct terminal leaf. The core gauge group is H=(SU(4) x Spin(5))/diag Z2; each branch carries only G=[SU(3) x SU(2)L x U(1)6Y]/Z6 gauge fields. On every edge there are three ordinary Dirac families in the restriction of R=(4,4) appropriate to that edge. The branch fermions still have both four-dimensional Lorentz chiralities; restricting the gauge group does not delete their vectorlike bulk components.

At v the common allowed gauge value is G. The core H/G tangential value is zero. At every terminal leaf all G tangential gauge values are allowed, with natural Neumann flux. The core short endpoint retains G_s. For fermions, let P_plus and P_minus be the rank-eight internal projectors commuting with G, with physical source L on P_plus and R on P_minus. These projectors are transported together with the physical long boundary frame when the Wilson background is moved into endpoint data.

Use canonical edge spinors and the positive norm

\[
\|\Psi\|^2=\int_0^T\!dy\,\Psi_0^\dagger\Psi_0
 +\sum_{j=1}^N\int_0^\delta\!dy\,\Psi_j^\dagger\Psi_j.
\tag{1}
\]

Positive edge weights can instead be included before canonical normalization, but the resulting vertex rule must then be stated in those canonical variables. No independent zero-norm boundary coordinates are introduced.

## 2. Exact self-adjoint vertex conditions

For the normal Dirac expression used in the core audit,

\[
D=\begin{pmatrix}0&-D_y-M\\D_y-M&0\end{pmatrix},
\]

the Green form at an edge endpoint is the signed pairing
epsilon(R_psi^dagger L_phi-L_psi^dagger R_phi), with epsilon=+1 at a terminal coordinate and -1 at an initial coordinate. Hence epsilon_core=+1 and epsilon_branch=-1 at v.

For each internal P_plus component impose

\[
L_j(0)=L_0(T)=\ell\quad(j=1,\ldots,N),
\qquad R_0(T)=\sum_{j=1}^N R_j(0).
\tag{2}
\]

For each P_minus component impose

\[
R_j(0)=R_0(T)=r\quad(j=1,\ldots,N),
\qquad L_0(T)=\sum_{j=1}^N L_j(0).
\tag{3}
\]

Substitution makes the sum of the signed Green forms vanish for any two domain elements. On each internal component, selected-source continuity supplies N independent conditions and complementary-flux conservation one more. The 2(N+1)-dimensional complex vertex trace space is therefore reduced to an isotropic subspace of dimension N+1, which is maximal isotropic. At each leaf set R=0 on P_plus and L=0 on P_minus. These and the retained short mixed condition are maximal isotropic endpoint conditions as well.

On the finite graph, the edgewise H1 domain with (2)-(3) and the leaf conditions consequently defines a self-adjoint Dirac operator with compact resolvent for bounded Hermitian scalar mass profiles and regular connections. Its norm is (1); self-adjointness does not mean that the signed Dirac spectrum itself is positive. The associated kinetic norm is positive and D squared is nonnegative. Continuity of one spinor component with a signed sum rule for the other is an established Dirac-Kirchhoff realization; see [Borrelli, Carlone and Tentarelli, A note on the Dirac operator with Kirchoff-type vertex conditions](https://arxiv.org/abs/1902.00012). The argument here also checks the projectors and orientations of this particular graph.

The conditions are G covariant because P_plus/P_minus and the identity maps between branch copies intertwine G, and all incident gauge transformations have the same G value at v. They are also covariant under the common family U(3). They are not H covariant at v, and no such claim is needed: v is the deliberately retained physical G reduction. This is not transparent full-H gluing through an artificial cut.

## 3. Eliminating the complete branch tower

For massless branches at Euclidean momentum p>0 the transfer in the real (L,iR) convention is

\[
\begin{pmatrix}\cosh(p\delta)&\sinh(p\delta)\\
\sinh(p\delta)&\cosh(p\delta)\end{pmatrix}.
\]

A complementary-zero leaf gives R_j(0)=i tanh(p delta) L_j(0) in the P_plus channel and L_j(0)=-i tanh(p delta) R_j(0) in the P_minus channel. Equations (2)-(3) therefore produce the positive common source kinetic response

\[
\boxed{K(p)=\frac{N\tanh(p\delta)}p},\qquad
z(p)=pK(p)=N\tanh(p\delta).
\tag{4}
\]

The Mittag-Leffler expansion of tanh gives the exact convergent Euclidean representation

\[
K(p)=\sum_{n=0}^{\infty}
\frac{2N/\delta}{p^2+M_n^2},\qquad
M_n=\frac{(n+1/2)\pi}{\delta}.
\tag{5}
\]

Thus the symmetric branch combination has induced mediator residues mu_n squared=2N/delta, and

\[
\gamma_n=\frac{\mu_n^2}{M_n}
=\frac{4N}{(2n+1)\pi}.
\tag{6}
\]

In particular gamma_0=4N/pi>2 for N>=2. This parameter relation follows from the specified graph, canonical norm and unit transmission rule. It is not chosen independently for each pole. The lowest pole alone supplies a fraction 8/pi squared of K(0); dropping the rest does not preserve the exact response or its ultraviolet limit. The full K behaves as N/p at large p, whereas a single finite mediator behaves as a constant divided by p squared.

The branch Hilbert space separates into one symmetric combination coupled to the core and N-1 orthogonal combinations. An antisymmetric combination has zero selected-source trace at its root and complementary-zero trace at its leaf. It therefore supplies an independent half-integer tower. These additional branch modes are real physical degrees of freedom, even though their determinant is angle independent.

For an internal plus/minus pair the eliminated branch cap is cosh^(2N)(p delta) in the same reduced physical-pair convention as the preceding audits. It must be restored when forming the full characteristic. For a massless core, set s=sinh(pT), c=cosh(pT), x=sin squared(theta/2). The reduced pair characteristic is

\[
D_{\rm red}(p,x)=(s+zc)^2+(1-z^2)x.
\tag{7}
\]

Its complete counterpart is

\[
\begin{aligned}
D_{\rm full}(p,x)
={}&\cosh^{2N-2}(p\delta)\bigl\{
[s\cosh(p\delta)+N c\sinh(p\delta)]^2\\
&\hspace{35mm}+[\cosh^2(p\delta)-N^2\sinh^2(p\delta)]x
\bigr\}.
\end{aligned}
\tag{8}
\]

For N=1 this reduces exactly to sinh squared[p(T+delta)]+x, including its cap. For N>=2 the residual cosh^(2N-2) factor accounts for the N-1 antisymmetric pair towers. No pole of a reduced response should be counted again as an extra mixed-system pole without (8).

The slope in (7) changes sign at p delta=artanh(1/N) for N>=2. A single positive unimodular transfer through one scalar interval would instead have the fixed positive coefficient ad-bc=1. The proposed graph genuinely changes that assumption; it does not contradict the old theorem. A sign-changing integrand slope is not, by itself, a proof of a stable or globally preferred broken vacuum.

At alignment the massless zero solutions have a common selected-source value on the core and all branches and vanishing complementary component. Their norm is proportional to T+N delta. There remains one L zero amplitude per plus component and one R zero amplitude per minus component per family; antisymmetric branch sectors have no zero modes. The new branches do not produce N additional massless SM families.

## 4. Gauge domain, caps and unchanged index

Let the core and each branch have positive common inherited gauge trace densities rho_c and rho_b. Equality between these two densities is a possible additional common-action prescription, not required for self-adjointness. Impose continuity of the allowed G connection at v, sum of the outward weighted G fluxes zero, core H/G Dirichlet value at v, and G Neumann conditions at each leaf. This is the positive closed quadratic-form realization of the graph gauge operator.

Eliminating a branch gives its allowed-root load rho_b p tanh(p delta). For the scalar core physical-end DtN form [[A,-B],[-B,C]], all N branches therefore replace C by

\[
C+h(p),\qquad h(p)=N\rho_b p\tanh(p\delta)>0.
\tag{9}
\]

The complete allowed physical-end matrix is 33 dimensional, with diagonal blocks A I_21 and (C+h) I_12 and the inherited overlap off-diagonal block. When all G factors use the restricted common trace, its angular factors are

\[
[1+F_W\sin^2\theta]^2
[1+(8/5)F_W\sin^2\theta],\qquad
F_W=\frac{B^2}{2[A(C+h)-B^2]}>0.
\tag{10}
\]

The N branch Dirichlet-root/Neumann-leaf gauge caps, on twelve G generators each, are angle independent. They and their antisymmetric towers must be included in absolute spectral bookkeeping. A branch is not just a localized fermion field: its gauge propagation has changed the leading Gaussian operator through (9), with no loop-order ambiguity about whether the term is present at tree level.

For the gauge differential, the allowed vertex-value dimensions are 21 at short far, 12 at v, and 12 at each of N leaves. The total edge Lie-algebra dimension is 25+12N. Hence

\[
\operatorname{ind}d=(21+12+12N)-(25+12N)=8.
\tag{11}
\]

The tree branches have no extra gauge-invariant Wilson cycle. Thus h0=12,h1=4 at enhanced endpoints and h0=9,h1=1 generically, as in the core. Defining the normal and ghost operators by the adjoint of this same weighted graph differential retains the relative real gauge weight 3/2; its index term cancels between angles. The minimal gauge contribution remains nonnegative relative to the equal enhanced endpoint energies. It must be computed using (9)-(10), rather than the old core-only gauge kernel.

## 5. Local anomaly test and limits of quantum claims

Each branch is a five-dimensional vectorlike Dirac carrier. At every terminal leaf its selected chiral content is the ordinary anomaly-free SM plus sterile-neutrino package. The short G_s package is likewise unchanged and locally anomaly-free. At v all G connections are identified, and the incident-edge matrix in the vertex condition is the same on every plus representation and its chirality-interchanged counterpart on every minus representation. The local gauge anomaly trace therefore factors into a common graph coefficient times the same SM-plus-N chiral trace, which vanishes. There is no obvious new perturbative local gauge anomaly requiring an added chiral family.

This is a local polynomial cancellation test. A particular regulator, determinant phase, global anomaly treatment, and any permitted Chern-Simons matching data must still respect the graph domain. The common-family quantum Ward identity is not proved merely by this cancellation. The construction is a valid classical and real-Gaussian graph module; it is not yet a complete interacting ultraviolet theory.

## 6. Physical axiom and freedoms that remain

The equal-amplitude Kirchhoff vertex is a definite physical choice. More general local self-adjoint conditions include

\[
L_j=\alpha_jL_0,\qquad
R_0=\sum_j\alpha_j^*R_j
\tag{12}
\]

on plus components, and the corresponding L/R interchange on minus components. The same Green-form and maximality proof applies. For identical massless branches this gives K=sum_j |alpha_j| squared tanh(p delta)/p. Even branch permutation symmetry allows a common free alpha, so S_N does not force alpha=1. G also permits different channel maps on q,ell,u,d,e,N. Equal canonical selected-source continuity must therefore be stated as the chosen minimal geometric vertex rule. It is motivated by the standard Dirac-Kirchhoff graph realization, not derived from a smooth higher-dimensional resolution supplied here.

Similarly, S_N can enforce identical branch lengths and data across branch labels, but it does not equate the H core with the G branches or eliminate the distinct G-invariant internal operator coefficients. The chosen branch action specifies a common canonical Dirac principal part, zero mass for (4)-(8), and the inherited gauge trace. G itself permits six fermion mass/kinetic channels, three gauge metrics, additional physical-vertex/leaf operators and higher derivatives. Absence of these terms is an explicit minimal matching restriction. Gauge and matter loop counterterms have not been shown to preserve it.

The remaining declared data include the integer N, branch length delta, core length/profile, branch and core gauge normalizations, the chosen mass data and this vertex rule. If a specified parent action fixes all normalizations and masses, the ratios in (5)-(6) then genuinely follow rather than reintroducing independent residues. The graph topology and length still require physical selection or stabilization; arbitrary profile functions have not ceased to be inputs.

This is a stronger candidate than an isolated mediator with independently chosen M and mu: it ties an entire fermion tower to actual branch geometry and supplies its gauge load at the same classical order. It is also an explicit change of domain and field content. A registered full determinant and vacuum test is necessary to decide whether it succeeds. No positive vacuum claim, mass fit, numerical scan or quantum protection claim is made by this domain audit.

## 7. Why a length minimum does not follow from the angular calculation

At fixed T,delta,N, an angle-independent cap cancels from V(theta)-V(theta_ref). When delta is varied, the same cap is length dependent. This includes the antisymmetric branch towers explicitly retained in (8), all eliminated gauge branch caps, and the coupled symmetric sector. They cannot be dropped from a length-stabilization functional merely because they did not affect the angular comparison.

There is a concrete local renormalization issue. Per unit four-dimensional volume, the heat-kernel vacuum functional has the schematic proper-time form

\[
\Gamma_{\rm vac}/\mathrm{Vol}_4
\sim\int_{\Lambda^{-2}}^\infty\frac{dt}{t}
(4\pi t)^{-2}\,[a_0t^{-1/2}+a_{1/2}+\cdots].
\tag{13}
\]

The leading coefficient is proportional to edge length and produces a local length times Lambda^5 divergence. Vertex/leaf terms produce Lambda^4 divergences. Mass and curvature data permit additional local terms. The renormalized action therefore includes, already in the massless flat graph,

\[
V_{\rm local}=\epsilon_{5,H}\,T
 +N\epsilon_{5,G}\,\delta
 +\tau_{\rm root}(N)+N\tau_{\rm leaf}+\tau_{\rm short},
\tag{14}
\]

with bulk vacuum-energy densities of mass dimension five and localized tensions of mass dimension four. This is an allowed operator statement, not an assertion that every coefficient is nonzero in a particular regulator. H and G have different bulk field content and do not force their coefficients to agree. Even a universal bulk coefficient would remain relevant if total length is varied.

At fixed T,N, the unknown renormalized branch coefficient adds N epsilon_5,G to the derivative with respect to delta. Consequently a putative extremum of a subtracted nonlocal Casimir term is not a derived extremum of the full length potential until this local matching datum is fixed. Setting it to zero by zeta regularization or a vacuum subtraction is a renormalization condition; the angular calculation does not supply that condition. In a flat fixed-coordinate family the leaf tensions in (14) are independent of delta, but they matter for comparing different N, and warped geometries can give them further length dependence.

Casimir stabilization is therefore possible in principle after the parent dynamics and renormalized local terms have been specified. This audit does not prohibit it. A second restriction is scale invariance: for a purely massless graph with only dimensionless fixed transmission data, the finite nonlocal vacuum energy is homogeneous of degree minus four under simultaneous T,delta -> sT,sdelta. It can in principle select a shape ratio, but cannot by itself have an isolated finite minimum of the overall size; a nonzero coefficient is monotonic under that rescaling, and a zero coefficient leaves a flat direction. A fixed external T or a matched mass/tension/gravitational scale changes that statement and is additional data.

Neither N nor delta/T is selected by the tower identity (5). S_N does not fix the root transmission alpha, and local G operators remain allowed as described above. Thus a finite set of unsuccessful angular tests is not an all-parameter no-go, while a successful angular point would not make an observable unavoidable. In particular the earlier transparent-interval profile-stabilization corollary cannot be transplanted into this changed graph without first proving its pointwise angular premise for the branched domain.
