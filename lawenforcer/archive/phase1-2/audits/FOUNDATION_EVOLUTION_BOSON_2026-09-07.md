# Bosonic evolution: principal energy, boundary constraints and a stationary forced problem

7 September 2026. New successor to the selected foundation action. No previous
artifact, Card, canon or manuscript is edited. The action, dimensional parameters,
relative PQ bundle and physical endpoint groups are those of
[FOUNDATION_ACTION](FOUNDATION_ACTION_2026-09-07.md). The statements concern that
one reduced four-dimensional graph theory. They do not assert a five-dimensional
Einstein truncation or a new ultraviolet theory.

**Results.** The mixed colour-character interaction changes the colour canonical
momentum, but changes neither the velocity Hessian nor the second-order wave
principal symbol. There is an exact positive bulk/sigma energy with cancellation
of the junction flux. The relative PQ source boundary condition admits the
corresponding energy and Lorenz-constraint treatment. At the stationary body,
the completed gauge/sigma and PQ operators, together with a newly explicit
closed radion/amplitude form, give a forced linear bosonic problem. This is a
useful component of a finite Grassmann-degree construction. It is not yet a
derivative-loss-free theorem for arbitrary spatially varying, self-consistent
bosonic backgrounds. The latter distinction is demonstrated by actual trace
orders and an energy-bounded curvature concentration sequence below.

## 1. Category, fields and positivity patch

Write the base as a time slab over a closed spatial three-manifold, initially
T3 for the stationary theorem. Each edge has fixed coordinate r in [0,1],
ell_l=L0 b and ell_s=s L0 b/4. The matter metric is

\[
 G_e=g+\ell_e^2dr^2,\qquad g=(-,+,+,+).
 \tag{1}
\]

The spatial dimension of an edge Cauchy slice is **four**, including r.
The boundary sigma lives over the three-dimensional base slice. There is no
independent variation of an additional Higgs: its Wilson transport is derived
from A_l,r. For the bosonic audit set the odd fields to zero; their eventual
currents are admissible forcing only when their bulk and boundary identities
are also supplied.

On the working patch assume a spacelike base foliation with positive lapse,
uniformly positive spatial metric, 0<b_-<=b<=b_+, fixed s>0, positive invariant
bulk gauge densities, m>0 and the positive compact sigma metric h_Sigma.
The chosen Einstein-frame radion/coefficient metric is positive as derived
in the gravity note. These conditions, with finite smooth coefficient bounds,
are sufficient for the positive kinetic blocks identified here. They do not
require a small background B, F_B or F_A. Constants in lower-order estimates
can depend on those background bounds. No estimate uniform as b->0 or s->0
is asserted.

The fourteen essential geometric restrictions remain six short coset
tangential values at J, four long coset values at J and four at the long far
end. Allowed endpoint parameters are independent K_s and K_l at J, K_l at
the long far end, and the full short group at its far end. The junction sigma
has target (K_s times K_l)/G_diag, of dimension eighteen. The actual local
algebra of allowed values has dimension thirty at J. Restricting it to its
twelve-dimensional reference stabilizer deletes legitimate gauge arrows and
is not a gauge fixing of the stated action.

The relative PQ parameter is zero at both endpoints. It has no independent
endpoint gauge charge constraint. Boundary trivializations and winding
holonomy sectors are retained. Local gauges below are local descriptions,
not a global unitary-gauge theorem on every admitted bundle.

## 2. The mixed term: an exact canonical correction, not a new kinetic ghost

For the anti-Hermitian long colour connection use

\[
 C_3(F)=\frac{(\operatorname{Tr}F)^2-3\operatorname{Tr}(F\wedge F)}{8\pi^2},
 \qquad S_{mix}=\int B\wedge C_3(F).
 \tag{2}
\]

Its global meaning is the previously specified integral differential
character; local formulas suffice for the following principal-symbol test.
On an oriented spatial four-slice write

\[
 B=B_0dt+\beta,\quad F=dt\wedge e+f,\quad
 e_a=F_{0a}=\dot A_a-D_aA_0.
\]
\[
 S_{mix}=\int dt\int_{\Sigma\times I}
 \left[B_0 C_3(f)-\frac{\beta\wedge
  (\operatorname{Tr}e\wedge\operatorname{Tr}f
                     -3\operatorname{Tr}(e\wedge f))}{4\pi^2}\right].
 \tag{3}
\]

There is at most one time differential in a nonzero five-form. Formula (3)
is linear in dot A and has no dot B. In this unintegrated presentation the
full colour canonical momentum therefore obeys the precise variational rule

\[
 \int\langle\Pi_A-\Pi_{A,el},\delta\dot A\rangle
 =-\frac1{4\pi^2}\int\beta\wedge
 [\operatorname{Tr}\delta\dot A\wedge\operatorname{Tr}f
                       -3\operatorname{Tr}(\delta\dot A\wedge f)],
 \qquad \Pi_B=\Pi_{B,el}.
 \tag{4}
\]

Thus the electric expression in ACTION_GRAPH (28) is the **mechanical**
momentum, not the complete colour canonical momentum when S_mix is present.
The previous pure-electric notation for the exact canonical generator needs
this correction. One may instead use mechanical momenta and their induced
noncanonical brackets, but cannot call those variables canonical and keep
their unshifted Poisson brackets. Integrating (2) by parts can move the shift
between potentials; it also changes the canonical boundary generating term.
It does not remove the physical interaction.

The velocity Hessian of (3) is zero. The positive Maxwell/Yang--Mills electric
Hessian is unchanged and the Legendre map in the electric velocities remains
invertible after the usual nondynamical time components have been separated.
In particular, the B_0 equation retains C3(f) in Gauss's law, and the colour
Gauss equation retains the divergence of the shift (4).

There is a separate necessary PQ improvement. Let Q_PQ denote the matter
density defined as the coefficient of delta B_0 in the action, with the
positive electric momentum convention of ACTION_GRAPH. Then

\[
 \partial_a\Pi_B^a+Q_{PQ}+C_3(f)=0,\qquad
 G_{PQ}[\lambda]=\int\Pi_B^a\partial_a\lambda
                      -\int\lambda[Q_{PQ}+C_3(f)].
 \tag{4a}
\]

The last integrals use the spatial volume density or four-form as
appropriate. Lambda vanishes at both relative endpoints. With canonical
brackets, (4a) gives delta B=d lambda and delta Q=i lambda Q. It also gives
the required transformation of the colour canonical momentum. Indeed,
delta_A[-integral lambda C3(f)]=integral d lambda wedge T3(delta A), so
delta_lambda Pi_A=-delta G_PQ/delta A equals precisely the change of (4)
under beta->beta+d lambda. There is no new physical change in its mechanical
electric part. The improvement reflects delta S_mix=integral d(lambda C3);
it must be present even though Pi_B itself has no topological velocity
shift. Replacing only the colour momentum in an old pure-electric generator
would still miss this PQ constraint. Equations (4),(4a) fix the sign without
interchanging canonical and mechanical variables.

The same fact follows without choosing time. Put

\[
 T_3(\delta A)=\frac{\operatorname{Tr}F\wedge\operatorname{Tr}\delta A
                         -3\operatorname{Tr}(\delta A\wedge F)}{4\pi^2}.
\]
\[
 \delta S_{mix}=\int\delta B\wedge C_3(F)
            +\int F_B\wedge T_3(\delta A)
            -\int_{\partial}B\wedge T_3(\delta A).
 \tag{5}
\]

The last term vanishes at the relative endpoints because their tangential
pullback B is zero. The bulk currents contain F_A F_A and F_B F_A, involving
only first derivatives of the connection potentials. Potential second
derivatives cancel by the Bianchi identity. Lorenz reduction therefore has
the same second-order diagonal wave principal part as the positive kinetic
action. Linearization about a smooth nonzero curvature gives first-order
background-curvature terms, not a modification of that highest-order symbol.

This does not mean that the currents or their effects on finite-frequency
stability can be discarded. It means specifically that no new inequality
such as "small B is required to make the kinetic matrix positive" follows
from this mixed interaction.

There is also an exact energy check. For an Abelian polarization
S_mix=k integral B wedge F wedge F, its variational four-form currents are
J_A=2k F_B wedge F and J_B=k F wedge F. For every vector X,

\[
 (\iota_XF)\wedge J_A+(\iota_XF_B)\wedge J_B=0,
 \tag{6}
\]

because it is k times the contraction of the identically zero six-form
F_B wedge F wedge F on a five-manifold. Polarization of the invariant trace
gives the same identity for (2). Energy transferred by one topological
current is received by the other. The primitive topological action has zero
metric stress. It neither contributes an omitted positive energy nor an
indefinite electric square. External freezing of one of its dynamical fields
would require including the work done by that external background instead.

## 3. A physical first-order bulk energy formulation

For the principal calculation use a flat local base frame and constant
positive ell; curvature, lapse, spatial metric and ell derivatives restore
the corresponding covariant coefficients and lower-order energy terms.
Temporal gauge is available on a local time slab: time transport preserves
the actual K endpoint reductions, and B_0=0 at the relative ends allows the
PQ time transport to stay identity there. This does not freeze sigma.

Use spatial connection variables A_a, electric curvature E_a=F_0a and
magnetic curvature H_ab=F_ab, with a=(i,r) in an orthonormal spatial frame.
Their principal evolution is

\[
 \partial_t A_a=E_a,\qquad
 \partial_t E_a=D^bH_{ba}+\text{currents},\qquad
 \partial_tH_{ab}=D_aE_b-D_bE_a.
 \tag{7}
\]

The zero-speed connection and curvature constraints are retained. The
positive symmetrizer is the electric/magnetic energy

\[
 E_{YM}=\sum_e\int_{\Sigma\times I_e}\sqrt q\,
       g_{5,e}^{-2}\left(\tfrac12|E|_q^2+\tfrac14|H|_q^2\right).
 \tag{8}
\]

For Q introduce P=D_tQ and R_a=D_aQ. Their principal equations are
dot Q=P, dot P=D^a R_a-m^2Q and dot R_a=D_aP-iE_{B,a}Q.
Their positive energy is integral (|P|^2+|R|^2+m^2|Q|^2).
The last term in the R equation is algebraic in the first-order unknowns.
So are the topological currents in (7), when curvatures themselves are used
as unknowns. These are constructive symmetric bulk principal blocks.

There remain characteristic zero-speed constraint components, as in
Maxwell theory. A symmetric bulk principal matrix alone is not a boundary
theorem for them. The boundary and Gauss conditions below are indispensable.

For spatially varying b and g the coefficients of the wave blocks depend
on these fields. In Einstein frame no second derivative of Q or A occurs
in the radion stress equation, and derivatives of b in the matter equations
multiply first derivatives of matter. The Wilson functional discussed below
adds no base derivative to this principal system. Harmonic gravity is a
separate constrained block; it is not proved here by calling matter positive.

## 4. The sigma field absorbs exactly the allowed boundary energy flux

Let k_a be the Killing vector on the compact sigma target induced by an
allowed endpoint generator. Write eta_0=D_t Sigma and eta_i=D_i Sigma in
the pullback target tangent bundle. The actual current is

\[
 j_\Sigma^0{}_a=h_\Sigma(k_a,\eta_0),\qquad
 j_\Sigma^i{}_a=-h_\Sigma(k_a,\eta_i).
 \tag{9}
\]

In temporal gauge the gauged wave-map equations have principal form
D_t eta_0=D_i eta_i, D_t eta_i=D_i eta_0+E_i^a k_a.
The pullback covariant derivatives include the target connection; the
remaining curvature/connection terms are lower differential order. The
second identity is the covariant commutator for the gauged target map.

At a junction endpoint the natural spatial condition is

\[
 P_k(g_5^{-2} n^aH_{ai}-j_{\Sigma,i})=0,
 \qquad P_m A_i=0,
 \tag{10}
\]

where m is the geometric forbidden complement, not the moving complement
of the diagonal stabilizer. The boundary charge condition is

\[
 P_k(g_5^{-2}n^aE_a-j_\Sigma^0)=0.
 \tag{11}
\]

There is one copy for each independent incident K value. At ends without
sigma use zero boundary current in the bosonic sector. Tangential electric
fields in the forbidden directions vanish because A_t,A_i take values in
the actual endpoint subalgebra. Hence they carry no extra uncancelled flux.

The bulk energy derivative contributes
integral_boundary g5^-2 n^a H_ai E_i. By (9)--(10) this is
-integral h_Sigma(eta_i,E_i^a k_a). The derivative of

\[
 E_\Sigma=\frac12\int_\Sigma
       [h_\Sigma(\eta_0,\eta_0)+h_\Sigma(\eta_i,\eta_i)]
 \tag{12}
\]

is the opposite term after spatial integration by parts. The highest-order
flux therefore cancels in E_YM+E_Sigma. It is not legitimate to replace
sigma by a prescribed Robin coefficient while omitting its energy and its
equation for a time-dependent interacting problem.

The same calculation gives boundary constraint propagation for smooth
solutions. The wave-map equation and the Killing identity imply the
covariant divergence of (9) vanishes in the absence of other sources.
The normal Maxwell/Yang--Mills equation then propagates (11) from its
initial value. With matter or Wilson forcing, their weak Ward identity
supplies the additional terms. Their signs must agree with the action.
The mixed colour current has zero normal component at a relative endpoint:
its normal component contains the tangential pullback of F_B=dB, which
vanishes there. Thus it adds no unaccounted endpoint colour flux to this
argument, though its bulk Gauss terms remain.

This is an energy identity for the enlarged system. It is not a proof that
the bulk boundary operator alone is strictly dissipative; sigma stores and
returns energy. Nor does it yet control every commuted trace needed for a
quasilinear Sobolev theorem.

## 5. Relative PQ: sourced boundary energy and Lorenz compatibility

The exact nonlinear scalar boundary equation in the fixed chart is

\[
 n^rD_r Q=\bar J_v,\qquad n^r=\epsilon_v/\ell_l,
 \qquad B_\mu|_v=0.
 \tag{13}
\]

It is a covariant inhomogeneous Neumann condition, or a Robin condition
in coordinate components once B_r is included. It is not homogeneous
Neumann data on a field with a nonzero source.

For static g,b and constant sources the scalar boundary flux in the energy
derivative is 2 Re(P* bar J_v)=partial_t[2 Re(J_v Q_v)]. Therefore the
conserved energy contains **minus** the source pairing, exactly as in the
action-variation note. Maxwell flux vanishes because F_0i at the relative
endpoints is zero. The topology-induced energy exchange is (6).

At any fixed x and ell, parallel transport along the interval reduces the
radial Q energy to a scalar massive interval problem with phased sources.
Completing its positive quadratic form gives the sharp uniform lower bound

\[
 E_Q(x)\geq-\frac{(|J_0|^2+|J_L|^2)\coth(m\ell)
                       +2|J_0J_L|\operatorname{csch}(m\ell)}{m}.
 \tag{14}
\]

Tangential and temporal kinetic terms are nonnegative in this physical
energy. On a patch ell>=ell_->0 the right side is uniformly finite per
base volume. The radius/source barrier and its quantum limitations remain
those of the selected action. Neither dropping the self energy nor
requiring a small B is needed for this lower bound.

For a concrete local Lorenz presentation set chi=div_G B and add the
usual bulk term -chi^2/(2g5P^2). Keep B_mu=0 as essential data. Variation
of the unconstrained normal B_r then gives chi=0 at the endpoints. For
the metric (1), whose ell is r-independent, this is partial_r B_r=0
in the endpoint trivialization. It is a gauge-fixed condition, not a
restriction that all physical gauge maps have zero normal derivative.

The residual gauge/ghost equation has principal operator Box_G and
Dirichlet ghost value c_PQ|ends=0. On the matter equation, the divergence
of the gauge-fixed Maxwell equation gives Box_G chi=0: the Q current is
conserved in the bulk and C3 is closed. Together with chi|ends=0 and
initial chi=dot chi=0, this propagates the Lorenz constraint for smooth
solutions. The initial Gauss equation is part of the dot chi condition.
Its integrated form allows normal electric flux at the ends; B_0=0
fixes potential, not that flux.

Corner compatibility has genuine content. In temporal gauge, with a flat
base chart but variable ell(t,x), differentiating (13) gives

\[
 n^rD_rP-i n^rF_{0r}Q
                    -\frac{\dot\ell}{\ell}\bar J_v=0
                     \quad\hbox{at the initial corner}.
 \tag{15}
\]

This follows from [D_t,D_r]Q=-iF_0r Q. A generic arbitrary P with a
homogeneous Neumann trace does not satisfy (15). Higher regularity requires
the further time-differentiated boundary identities. Similarly, residual
Dirichlet ghosts solving their equation have the compatible derivatives
required to preserve the gauge-fixed domain; value Dirichlet data alone
is not a proof of off-shell BRST closure on an arbitrary operator domain.

## 6. Non-Abelian Lorenz gauges and moving frames

The corresponding local mixed presentation is transparent at a boundary
reduction g=k plus m. Impose the physical P_m A_mu=0 and choose
P_k A_n=0 as a normal gauge condition. With plain Lorenz gauge, variation
of the remaining A_n components gives P_m chi=0. The normal reduced gauge
equation, (10)--(11), and the boundary Ward identity give P_k D_n chi=0.
Consequently the homogeneous constraint subsidiary system has Dirichlet
m and covariant Neumann k data. Initial chi=dot chi=0 then gives chi=0
whenever that smooth mixed subsidiary problem has uniqueness.

The infinitesimal residual/ghost conditions preserving this local normal
gauge are

\[
 P_m c|_v=0,\qquad P_kD_n c|_v=0.
 \tag{16}
\]

The allowed k values at J are independent and act on sigma. This is one
plain-Lorenz presentation retaining gauge/Goldstone mixing. It is **not**
the boundary R_xi gauge in which the previous completed Gaussian complex
has the Robin ghost d^dagger d. The latter gauge includes the sigma
gauge-fixing function and its associated boundary terms. Its positive
paired operators can be used together as in section 8; its ghost domain
cannot be combined with a different gauge fixing while leaving out the
compensating vertices. The physical action and gauge group are common;
the gauge-fixed Hessians need not be identical.

All assertions in this paragraph are local gauge/constraint constructions.
A smooth nonlinear gauge transformation attaining the chosen mixed gauge,
its corner compatibility, and an unrestricted Sobolev estimate for that
whole system are separate analytic requirements. There is no assertion of
a global gauge slice on all faithful bundles.

The fundamental description keeps geometric projectors fixed and retains
A_r and sigma as fields. If a local moving frame U(x,t) or Wilson-dependent
projector is used instead, it transforms the **whole** connection. For an
orthogonal projector P, differentiation of P^2=P gives P(dP)P=0. A unitary
frame connection transporting its image must satisfy

\[
 \partial_\mu P=[C_\mu,P],\qquad
 C_\mu=[\partial_\mu P,P]+C_{\mu,\mathrm{diag}},
 \tag{17}
\]

with anti-Hermitian diagonal freedom. The induced derivative couplings and
the polarization current of ACTION_GRAPH (19) are required. The off-diagonal
formula alone does not generally define a flat connection in several
spacetime directions. Local unitary trivializations supply compatible full
connections; they do not justify freezing the projectors' derivatives.

## 7. The Wilson interaction has a tame base-local variation

Let partial_r U(r,0)=-A_r U(r,0), W=U(1,0). Its variation is

\[
 \delta W=-\int_0^1U(1,r)\delta A_r(r)U(r,0)dr,
 \qquad \|\delta W\|\leq\|\delta A_r\|_{L^1_r}
                                  \leq\|\delta A_r\|_{L^2_r}.
 \tag{18}
\]

Unitary transport gives the estimate without an exponential depending on
the size of a real-time noncompact transport. Differentiating in base
coordinates gives finite sums of ordered integrals. On a bounded
H^k_x L^1_r patch, k>3/2, the base Sobolev multiplication estimate therefore
makes W and the derivative of the chosen smooth finite Wilson potential
locally Lipschitz at the same base order. Smooth endpoint sigma insertions
obey the same local target-chart estimate.

Thus its distributed A_r force introduces no extra derivative loss in the
base coordinate, and no change in the bulk wave principal part. It is
nonlocal in r and local in x. A base domain-of-dependence estimate integrates
over the whole internal graph above each x; it does not assert locality
between two r points. An independently varied Higgs field would duplicate
this force rather than improve the evolution problem.

## 8. A fixed stationary-body forced bosonic theorem

There is a stronger result on the selected exact stationary body of
FOUNDATION_ACTION section 6: constant b=1,c=c_*, generic w=w_*, flat base
and colour curvature, the compatible sigma reference, B=0, real positive
source profile v(r), and zero odd body fields. All following operators act
on this same body. The mixed term starts at cubic fluctuation order because
the body has B=F_colour=0, and hence contributes no quadratic operator.

In the completed boundary R_xi gauge, let d be the actual closed augmented
graph differential including its eighteen boundary coordinates. The gauge
and Goldstone/normal components use A0=d^dagger d and A1=d d^dagger with
their existing positive self-adjoint domains. The finite Wilson Hessian is
a bounded form on its actual Wilson direction. At this reference it is
nonnegative. The sourced PQ vector/ghost block is the established massive
Dirichlet operator; its physical normal/phase block is the established
two-by-two profile-dependent Robin operator with its positive factorization.
Those signs and endpoint factors are part of these operators, not fresh
assumptions that a massive pencil is positive.

The radion/amplitude block also has a fixed closed form. Put beta=delta b,
q=delta v, and a dot over neither: v_b'=partial_b v_b|b=1 is a fixed smooth
function of r. Define

\[
 a(q,q)=\int_0^1\left[L_0^{-1}|\partial_rq|^2
                                      +L_0m^2|q|^2\right]dr.
\]
\[
 h(q)=\int_0^1[-L_0^{-1}(\partial_rv)(\partial_rq)
                                      +L_0m^2vq]dr
                         =-a(v_b',q).
 \tag{19}
\]

The second equality is the derivative of the complete sourced stationarity
equation; its boundary terms are included. With the selected counterterm,
the exact Einstein static Hessian is

\[
 \mathfrak q(\beta,q)=a(q-\beta v_b',q-\beta v_b')
                       +U_{on}''(1)\beta^2,
 \qquad U_{on}''(1)=\tfrac32M^2m_r^2>0.
 \tag{20}
\]

It is a closed positive form on R plus H1(I), in the retained kinetic
Hilbert metric diag(3M^2/2,L0 I). The shift q->q-beta v_b' is bounded and
invertible on that form domain. Standard integration by parts of this very
form defines its natural coupled Robin/radius operator: the variable
radius boundary condition is already included, without demanding that q
obey a false homogeneous Neumann condition independently of beta.
The associated self-adjoint operator is strictly positive. Tangential
derivatives add the positive base Laplacian in this stationary product.
The coefficient block has its supplied positive mass; it does not mix with
this block at the chosen zero-fermion body.

Consequently each of these **bosonic quadratic blocks** admits a unique
forced wave evolution on its energy space. For a nonnegative self-adjoint
A on the completed Hilbert space, the formula is

\[
 u(t)=\cos(t\sqrt A)u_0+
       \frac{\sin(t\sqrt A)}{\sqrt A}u_1+
       \int_0^t\frac{\sin((t-s)\sqrt A)}{\sqrt A}f(s)ds.
 \tag{21}
\]

The quotient at zero is its continuous value t, so the massless graph
kernels are retained. Here A includes the base Laplacian and the fixed
graph operators/form (20). Smooth data and forcing satisfying the domain
compatibilities give smooth solutions; arbitrary energy data give the
usual energy solution. Negative bounded lower-order perturbations would
give finite-time growth rather than invalidate the wave construction,
but no such perturbation is needed for the stated stationary blocks.

Inhomogeneous linear conormal data do not invalidate this construction.
For a matrix Robin condition n rho D_r a+S a=j at an endpoint, choose a
smooth collar lift with endpoint value zero and outward weighted derivative
j. Its trace kills every S cross term, including the coupled junction
matrix. Disjoint endpoint collars give such lifts independently. Essential
values are lifted by the endpoint zero jet; complementary Neumann/Robin
data by the first jet. After subtraction the problem has the homogeneous
operator domain and forcing obtained by applying the smooth maximal
differential expression to the lift.

For A1 the domain of d^dagger fixes the allowed normal value relative to
the finite Goldstone coordinate; the other condition fixes the geometric
complementary derivative. These are complementary zero/first jets, so the
same lift works, keeping the finite Goldstone equation as an explicit
Hilbert-space component. The sourced PQ Robin block uses the identical
zero-value/assigned-derivative construction. The radius/amplitude block
can instead use its form (20), which already couples those data. A lift
does not prove derivative-free bounds at arbitrary finite Sobolev order:
its two time derivatives enter the transformed forcing. It does prove a
concrete solution procedure for smooth compatible forced coefficients.

The forced gauge-fixed solution represents a physical forced solution
only when its source satisfies the **weak linearized Ward identity** with
the actual boundary gauge generator R0: pairing the source with R0 epsilon
must vanish for every compactly supported allowed gauge parameter, with
all conormal and sigma source pairings included. Together with the initial
Gauss and gauge constraints this gives the homogeneous subsidiary gauge
equation. Merely solving (21) with arbitrary vector and boundary currents
does not establish that identity.

## 9. What this permits in a finite Grassmann hierarchy

For a fixed finite Grassmann algebra, expansion about the exact stationary
body is triangular in degree. At each positive degree the unknown
coefficient occurs through the fixed linearized body operator; nonlinear
terms at that degree depend on already determined lower positive degrees.
The smooth bosonic forced construction above supplies its even part.
Topological currents become explicit lower-degree forcing. They cannot
silently be omitted from that forcing or from its canonical constraints.

The conclusion is conditional on compatible odd solves and gravitational
constraints, not a theorem that any initial odd data extends. On the
compact base, let epsilon be an unbroken covariantly constant generator in
the kernel of the stationary Gauss operator. Pairing Gauss's equation with
epsilon gives a zero-total-source-charge solvability condition. At generic
Wilson angle the gauge complex has the previously derived nine such
internal zero modes before its base dependence is included. A conserved
nonzero fermionic source charge does not satisfy the condition merely by
being nilpotent. The lower-order Ward identity propagates a correctly zero
charge; it does not set its initial value to zero.

The compact gravitational linearized constraints have analogous possible
zero-mode solvability conditions at a background with Killing fields.
Those belong to the gravitational/fermionic audit. It is therefore correct
to claim a finite smooth hierarchy only for data satisfying the constraint
conditions at each required degree, together with a verified odd boundary
solver. The stationary bosonic theorem supplies an actual ingredient; it
does not bypass linearization stability or construct a nonlinear real-body
Sobolev theorem by truncating Grassmann degree.

## 10. The unresolved estimates are concrete

In four spatial bulk dimensions, first-order curvature products are not
controlled in L2 by the physical energy alone. An explicit interior example
uses one traceless colour Cartan generator T and a compactly supported
one-form a on a four-ball with da wedge da nonzero. Such an a is obtained
by cutting off x1 dx2+x3 dx4 outside an inner ball. Put

\[
 A_\varepsilon(x)=\varepsilon^{-1}a(x/\varepsilon)T,
 \qquad F_\varepsilon=\varepsilon^{-2}(da)(x/\varepsilon)T.
 \tag{22}
\]

Its Yang--Mills curvature L2 norm stays fixed, while
||C3(F_epsilon)||_L2 scales as epsilon^-2. It obeys every endpoint
restriction since its support is away from the boundary. Thus the actual
PQ source C3(F) is not a bounded locally Lipschitz map from the curvature
energy norm to L2. This is a counterexample to that proposed elementary
energy-space Picard argument, **not** a proof of ill-posedness of the
physical equations in every function space.

For high regularity, bulk potential Hs with s>3 supplies the usual
W1,infinity control on a four-dimensional slice, and the corresponding
curvature products can be estimated. The boundary coupling still needs a
coupled estimate: if a potential has Hs regularity, its electric trace is
generally only H^(s-3/2) on the three-dimensional boundary. The boundary
sigma velocity at matching wave order asks for H^(s-1). Treating that
electric trace as a freely prescribed forcing loses one half derivative.
The exact cancellation in section 4 suggests how to recover control by
commuting the **joint** equations, but is not the missing estimate itself.
Moving-frame commutators and differentiated corner conditions must be
included at those same orders. Normal derivatives can be recovered from
the bulk equations only after their boundary constraints are controlled.

Two primary PDE results indicate the relevant proof mechanisms and their
limits. [Kreiss, Reula, Sarbach and Winicour](https://arxiv.org/abs/0807.3207)
prove well-posedness for a specified class of quasilinear wave boundary
systems after a symmetric-hyperbolic, maximally dissipative reduction;
their hypotheses include a structural condition on the tangential boundary
couplings and compatibility of the data. The conservative sigma boundary
system here has not been shown to satisfy those hypotheses merely by
writing (8). [Marta](https://arxiv.org/abs/2404.05855) proves local
well-posedness for a semilinear wave/Wentzell system on a prescribed smooth
time-dependent compact manifold with specified non-derivative, subcritical
nonlinearities. That scalar theorem does not cover our derivative gauge
currents, independent coset variable, changing gauge constraints and
self-consistent g,b by substitution of names.

What remains to prove is a joint high-order energy or resolvent estimate,
a compatible gauge reduction, and iteration for these actual boundary
nonlinearities. The bulk principal positivity, canonical topological
correction, smooth boundary compatibility, stationary forced operators and
the failure of the simpler energy-norm shortcut are already determined.

This does not contradict the separate coupled invariant-sector theorem in
[the gravity companion](FOUNDATION_EVOLUTION_GRAVITY_2026-09-07.md). That
sector sets gauge/phase and odd excitations to zero while retaining the
entire real sourced messenger and spatially varying g,b,c. Its special
flux variable v_r-bA' has zero endpoint value, and its exact defining
identity bounds the source traces without the generic gauge/sigma trace
forcing considered here. An independent review found its dimensional
factors, normal recovery and stated high-regularity compatible-data
iteration consistent. Its conclusion remains limited to that invariant
sector and the positive field patch.

## 11. Independent finite checks and their limits

[The checker](FOUNDATION_EVOLUTION_BOSON_2026-09-07_CHECKS.py) records
**23 exact rational checks** in
[FOUNDATION_EVOLUTION_BOSON_2026-09-07_CHECKS.json](FOUNDATION_EVOLUTION_BOSON_2026-09-07_CHECKS.json):
one five-form time split, five components of the metric-free current
identity, sixteen electric velocity-Hessian entries and one finite Schur
completion. Its result records the script and note hashes. These are
independent checks, separate from the root synthesis's 26-check result.
They verify sign and algebra witnesses. The general exterior identities,
closed forms, domain statements and PDE scope rely on the written
derivations; a passing finite checker is not a well-posedness certificate.
