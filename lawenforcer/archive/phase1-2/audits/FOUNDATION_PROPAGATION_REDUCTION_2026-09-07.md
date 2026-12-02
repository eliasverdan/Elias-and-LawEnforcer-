# Exact removal of the compact reduction in the carrier-only branch

7 September 2026. Constructive continuation of
[foundation configuration step 1](FOUNDATION_CONFIGURATION_2026-09-07.md).
Only this new note is changed. The statement concerns a selected presentation
redundancy, its mathematical equivalence and a restricted causal comparison;
it does not assume a completed quantum-gravity action or prove the full QME.

**Result.** In the carrier-only branch, the condition on the short bundle is
independent of R. One can therefore select a reduced field groupoid with no R,
or equivalently add the fibrewise pair groupoid of reductions to the previous
presentation. The forgetful functor from the latter presentation is an exact
equivalence of ordinary groupoids. This is a new, explicit selection of
redundancy, not an equivalence of the earlier R-distinguishing groupoid under
its old arrows. An action, operator and quantum datum descend only if they
factor through this equivalence, including domains and phase transport.

## 1. The fibre of reductions is explicitly contractible

Fix g and the connected compact-reduction category of the Spin_0(6,4) frame
bundle used in the configuration note. Choose one reference splitting
V_g=V_+^0 direct_sum V_-^0, with positive metrics G on V_+^0 and -G on V_-^0.
Every negative rank-four subbundle transverse to V_+^0 is the graph of a
bundle map T:V_-^0 -> V_+^0. Every maximal negative plane is transverse:
a nonzero vector in its intersection with V_+^0 would be both negative and
positive. Its negativity is precisely

\[
 G(Tv+v,Tv+v)=\|Tv\|_+^2-\|v\|_-^2<0\quad(v\ne0),
 \qquad I-T^\dagger T>0.
 \tag{1}
\]

Thus the smooth reduction space is the pointwise open operator-norm ball

\[
 \operatorname{Red}_g\simeq
 \{T\in\Gamma(\operatorname{Hom}(V_-^0,V_+^0)):
                    \|T(x)\|<1\text{ for every }x\}.
 \tag{2}
\]

The positive subbundle is the G-orthogonal complement; it adds no independent
choice. The connected orientation/spin conventions are those already fixed.
Equation (2) is convex, even for noncompact X, and T -> tT, 0<=t<=1 is an
explicit contraction. Its local fibre dimension is 6x4=24. This proves more
than bundle-isomorphism independence: no disconnected R sector is lost in
this category. It does not assert that all infinite-dimensional topologies,
functional measures or growth-restricted section spaces have been completed.

Existence of a reference can be shown without a natural observer. Choose any
auxiliary positive metric k on V=Sym^2 T*X and write G_g(u,v)=k(u,B_g v), so
B_g is k-self-adjoint and invertible. Pointwise functional calculus gives

\[
 J_0(g)=B_g(B_g^2)^{-1/2},\qquad
 G_g(u,J_0(g)u)=k(u,|B_g|u)>0.
 \tag{3}
\]

The eigenspaces of J_0 give a smooth reference reduction. Smoothness here is
the ordinary smooth dependence of finite matrices away from zero spectrum,
applied fibrewise. It does not require a uniform spectral gap at spatial
infinity. The arbitrary k is a device for constructing a presentation, not
additional physical data in the reduced theory. Alternatively the future
observer formula in the configuration note supplies a reference.

By the [carrier theorem](FOUNDATION_CONFIGURATION_CARRIER_2026-09-07.md), on
X homotopy equivalent to Sigma^3 the condition is exactly
rho_2 c_1(det F)=0 for every g,R in the selected spin category. Changing R
does not change the admissible reference-SM sectors. It does not restore the
excluded odd determinant sectors, or turn the parity condition into a complete
criterion on closed four-dimensional homotopy types.

## 2. The exact functor equivalence and the change of arrows

Let C_0 be the configuration groupoid in step 1 with R omitted from its
objects, retaining all its other fields, genuine graph/PQ gauge arrows and
spin diffeomorphisms. Replace its carrier predicate by rho_2 c_1(det F)=0.
An object b includes g, the graph connections, sigma, coefficients, radius,
PQ and matter fields; b is not a radius variable in this section.

Define C_pair as follows:

\[
 \operatorname{Ob}(C_{\rm pair})=\{(b,R):b\in C_0,\ R\in\operatorname{Red}_g\},
\]
\[
 \operatorname{Hom}_{C_{\rm pair}}((b,R),(b',R'))
       :=\operatorname{Hom}_{C_0}(b,b').
 \tag{4}
\]

Composition and inverses are those of C_0. In particular over id_b there is
one arrow from every R to every R', with only the identity at R=R'. This is
the fibrewise pair groupoid. An arrow covering a base diffeomorphism can be
regarded as its usual transport followed by the unique presentation arrow
to R'. No principal Spin(6,4) gauge connection is added, and no existing
compact gauge transformation is being reinterpreted as this new arrow.

The projection

\[
 p:C_{\rm pair}\longrightarrow C_0,\qquad (b,R)\longmapsto b
 \tag{5}
\]

is fully faithful by (4) and essentially surjective by (2)--(3). Hence it is
an equivalence of groupoids. A choice R_0(b) gives an explicit quasi-inverse;
the natural isomorphism from (b,R_0(b)) to (b,R) is the unique arrow over id_b.
This proof needs no diffeomorphism-natural choice R_0. Automorphism groups of
physical objects are unchanged: Aut_Cpair(b,R)=Aut_C0(b), rather than this
group times an extra stabilizer. Ordinary invariant functions satisfy

\[
 S\text{ invariant under the pair arrows}
 \quad\Longleftrightarrow\quad S(b,R)=S_0(b).
 \tag{6}
\]

For such an action the R Euler--Lagrange expression is identically zero. This
removal is not solving an algebraic field equation R=R(g), integrating out a
heavy mode, or computing a determinant for R fluctuations. Its exactness comes
from choosing the redundant presentation of an R-free theory.

The original groupoid C_old required base arrows to transport R geometrically
and had no pair arrows. The map C_old -> C_0 is generally not fully faithful:
different reductions could not previously be related over id_b. Therefore
(5) is an exact result for a new chosen redundant presentation, not a proof
that arbitrary dynamics on C_old secretly had this redundancy. The action
was not fixed in step 1, so selecting the descending branch is available now.

For families, (4) is the pullback-groupoid construction along the projection
of the reduction bundle. Its groupoid/stack interpretation keeps coherence
without a universal gauge slice. A differentiable or Sobolev model additionally
requires the chosen spaces of sections and local-section regularity; the
ordinary equivalence above does not construct a functional measure.

## 3. What must descend: the exact operator and phase criterion

The strongest implementation defines all physical data on C_0 first and
pulls them back through p. It then omits R entirely. In a representation that
still uses R, the precise sufficient descent package is a common reduced
carrier H_b and isomorphisms U_R:H_b -> H_(b,R), with

\[
 D_{b,R}=U_RD_bU_R^{-1},\qquad
 \operatorname{Dom}(D_{b,R})=U_R\operatorname{Dom}(D_b),
 \tag{7}
\]

and the same transport of all observables, graph boundary coordinates and
trace relations, Hermitian forms, grading/Real data, regulators and finite
matching terms. For Hilbert operators the maps are unitary in their specified
inner products. Pair transport is U_R' U_R^{-1}, so it obeys the exact cocycle
law and identity. A claimed equivalence based only on identical eigenvalues,
equivalent norms or an unlabelled mode count does not satisfy (7).

If R varies with spacetime, derivatives of U_R are part of (7). In a local
presentation a connection transforms as

\[
 \nabla_R=U_R\nabla_0U_R^{-1},\qquad
 A_R=U_RA_0U_R^{-1}-(dU_R)U_R^{-1}.
 \tag{8}
\]

Similarly a time-dependent Hilbert-frame change gives
H_R=U_RH_0U_R^{-1}+i(dot U_R)U_R^{-1}. Dropping these terms can create
R dependence even when every constant-R spectrum is isospectral. Moving
projectors and heavy/light decompositions must transport their Berry and
complement terms as well.

For a determinant or Pfaffian line, its section, phase, connection and
counterterm convention must descend along the pair arrows. Transport must
have trivial pair holonomy, including the identity arrow; a residual
projective phase violates descent. Contractibility of Red_g alone does not
prove this: a connection can have nonzero curvature and holonomy around
contractible loops. Defining the line and quantum data as pullbacks from C_0
is a sufficient exact construction; proving that a pre-existing regulator
does so is a separate task. This condition is particularly relevant to the
still-open complete graph and dynamical-gravity regulator.

There is no factor integral DR to evaluate in the reduced presentation.
Integrating an R-independent integrand against an independently chosen
R-measure and calling its infinite fibre volume one is not this construction.
A b-dependent fibre normalization would change the effective action. The
measure, if one is constructed, belongs to C_0 and is represented consistently
on C_pair. Ordinary reduced amplitudes and normalized observables are then
unchanged by definition and the equivalence; their existence is not supplied
by that statement.

## 4. Local BRST contractible pairs: what is proved and what is not

In a local coordinate presentation (2), let u^a, a=1,...,24 be the even
reduction coordinates and eta^a their odd presentation ghosts, of ghost
number one. The vertical differential is

\[
 \delta u^a=\eta^a,\qquad \delta\eta^a=0,
 \qquad\delta(\text{reduced fields})=0.
 \tag{9}
\]

It is the tangent/de Rham differential of the pair fibres, not the adjoint
BRST algebra of a new noncompact Yang--Mills group. Include every spacetime
jet u^a_I,eta^a_I. With

\[
 N=\sum_{a,I}(u^a_I\partial_{u^a_I}+\eta^a_I\partial_{\eta^a_I}),
 \qquad\kappa=\sum_{a,I}u^a_I\partial_{\eta^a_I},
 \qquad\{\delta,\kappa\}=N,
 \tag{10}
\]

every delta-closed term of positive N degree is delta-exact. The homotopy
preserves the local jet algebra and commutes with total derivatives, so the
same removal applies to the relative local complex modulo spacetime total
derivatives under the usual regular/formal hypotheses. The scaling contraction
stays inside (2). In a smooth fibre algebra the integrated scaling homotopy
gives Id minus evaluation at u=eta=0 instead of division by an integer degree.
This is the standard contractible-pair argument, explicitly proved in
[Barnich, Brandt and Henneaux, section 2.7](https://arxiv.org/pdf/hep-th/0002245).

If a reduced nilpotent BV/BRST complex already exists and its differential is
independent of these pairs in a product presentation, adding (9) changes no
local cohomology. A local BV presentation adds the term integral u*_a eta^a,
with corresponding antifield pair delta eta*_a=-u*_a, delta u*_a=0 in the
convention delta u=partial S/partial u*. A nonminimal pair
delta bar_eta=B, delta B=0 permits the algebraic gauge u=0. These statements
describe a resolution of the selected redundancy, not new physical modes.

In a geometrically covariant field chart the base diffeomorphism differential
also acts on u and the chart depends on g. One must transport the product
complex, or use the vertical contracting homotopy and its compatible
filtration; simply adding (9) to inconsistent transformation laws would not
prove nilpotency. Unpaired boundary modes, forbidden singular functions,
growth conditions not preserved by the homotopy or a regulator anomaly require
their own check. In particular this doublet argument does not establish the
missing full dynamical-metric QME, global determinant phase or measure.

## 5. The no-natural-observer boundary and the geometric content lost

The construction selects no observer. The flat Lorentzian metric germ has
SO_0(1,3) isotropy, with no invariant timelike line. Therefore a universal
local finite-jet, Lorentz/Diff-natural observer selector cannot be extracted
from that germ, as proved in
[Gate 603](../gates/600-699/LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md).
The references k or R_0 used in a proof of (5) need not be natural because
the reduced object and its observables do not depend on them. Eliminating a
presentation variable is different from constructing an invariant positive
pointwise norm out of the metric alone. The Gate-591 obstruction to such a
majorant for the original homogeneous fibre remains unchanged.

The retained content is the metric section g, fixed spin/global-group data,
the carrier compatibility restriction, independent graph connections and all
the selected matter/sigma/coefficient/PQ/radius fields. The discarded physical
content is a preferred positive/negative vertical splitting, its 24 putative
scalar coordinates, a pointwise internal-to-geometric soldering, an action
for gradients of R, and any spectrum or localization defined specifically by
R without descent. The compact group type and its induced bundle class remain;
they do not specify a metric-origin propagation law. In particular lambda's
original selector status and the quantum-gravity constraint problem are not
resolved by this removal.

This is an exact minimal branch available at the current stage because the
candidate selected the graph as its internal propagation target and did not
insert the Bott extension. It is not a theorem that every earlier geometric
proposal belongs to that branch.

## 6. When an R-dependent Bott choice obstructs removal

The positive Bott construction uses a chosen chart, Euclidean transverse
principal symbol, weight, confining profile and additional bulk/endpoint
modules. If these vary with R, condition (7) must be proved for their full
operators, interactions and moving domains. It does not follow from a unique
ground state or an index of one. In particular a physical ground-state
projection can have a nonzero complement derivative even when its Berry
connection vanishes. The explicit normalized Gaussian in
[SPINOR_COUPLED_VACUUM](SPINOR_COUPLED_VACUUM_2026-09-07.md) gives

\[
 u_{\tau,a}(z)=(\tau/\pi)^{9/4}e^{-\tau|z-a|^2/2},
 \quad \langle u,du\rangle=0,
\]
\[
 \|(1-|u\rangle\langle u|)\partial_\mu u\|^2
 =\frac9{8}(\partial_\mu\log\tau)^2
        +\frac{\tau}{2}|\partial_\mu a|^2.
 \tag{11}
\]

The identity follows from Gaussian second and fourth moments. If tau or a is
defined by the reduction, an uncompensated low-energy kinetic term of (11)
distinguishes reductions. This is a concrete failure of descent, not evidence
that zero Berry connection makes the observer auxiliary. Compensating all
frame-derivative terms as in (8), together with all interaction and heavy-mode
terms, would be a different assertion requiring proof.

More sharply, the original indefinite fibre Dirac square has principal symbol
G^{-1}(xi,xi)I, negative in some directions and degenerate on nonzero null
covectors. A positive Bott square has a different elliptic symbol. Density
changes or bundle similarities cannot identify these scalar principal symbols.
Thus (5) cannot be used to relabel that actual change of propagation as gauge.
A separately selected R-independent internal positive model may descend, but
its geometry, modules, action and matching remain explicit physical inputs.

## 7. A positive Lorentzian comparison that does not need a vertical R

There is a useful exact result for ordinary four-dimensional Lorentzian Dirac
propagation. It explains why avoiding a preferred observer need not prevent
a positive space of solutions. This is a statement about the spacetime Dirac
operator, not the signature-(6,4) vertical Dirac operator.

Use g of signature (-,+,+,+), gamma matrices satisfying
{gamma^mu,gamma^nu}=-2g^{mu nu}, and the usual compatible Dirac adjoint.
For a unitary internal connection and a Hermitian internal mass M commuting
with spacetime Clifford multiplication, let

\[
 (i\gamma^\mu\nabla_\mu-M)\psi=0,\qquad
 j^\mu(\psi,\phi)=\bar\psi\gamma^\mu\phi.
 \tag{12}
\]

The Dirac equation and its adjoint give
(nabla_mu bar psi)gamma^mu=i bar psi M and
gamma^mu nabla_mu phi=-iM phi. Hence

\[
 \nabla_\mu j^\mu=0,\qquad
 (\psi,\phi)_{\mathcal S}
 =-\int_{\mathcal S}n_\mu j^\mu(\psi,\phi)\,d\mathcal S.
 \tag{13}
\]

For smooth spacelike-compact solutions on a globally hyperbolic spacetime,
or for sufficient decay with no other boundary flux, Stokes' theorem makes
(13) independent of the spacelike Cauchy surface S. In an adapted orthonormal
frame -n_mu j^mu(psi,psi)=psi^dagger psi; it is positive. Uniqueness of the
Cauchy problem makes the form nondegenerate on solutions. Cauchy evolution
therefore identifies their completed one-particle data spaces isometrically.
The locally covariant construction and this Cauchy inner product are developed
in [Sanders, The locally covariant Dirac field, lemma 4.3](https://arxiv.org/pdf/0911.1304),
whose opposite spacetime-sign convention has been adjusted explicitly here.

The local density measured by an arbitrary observer is not independent of
that observer: contracting j with a different timelike vector on a fixed
surface changes it. Surface independence instead transports the solution and
uses the normal and induced measure of each Cauchy surface. It neither supplies
an invariant pointwise positive majorant nor selects a preferred vacuum,
Hamiltonian time, positive-frequency splitting, Hadamard state, temperature
or Fock representation. A solution-space isometry does not assert unitary
equivalence of arbitrary state-selected many-particle representations.

For a fixed positive internal graph Hilbert space with a self-adjoint graph
mass operator and common x-independent domain, the same calculation can be
performed in that Hilbert space: symmetry cancels the internal mass terms.
The internal inner product includes the positive augmented boundary kinetic
coordinates. In an edge presentation the integrated current consists of the
bulk integrals plus those boundary current terms, and the graph Green form
cancels between them. Its Majorana/Real version is a polarized current on the
complexified one-particle space; it is not a new conserved particle-number
U(1) for Majorana fields. These fixed-domain product hypotheses are essential.
For moving coefficients, reductions or boundary domains, their differentiated
kinetic maps and domain connection must be included before claiming conserved
current or well-posed propagation. General causal results for suitable Dirac
and symmetric-hyperbolic operators are treated by
[Bar, Green-hyperbolic operators on globally hyperbolic spacetimes](https://arxiv.org/abs/1310.0738);
the actual hybrid graph extension still needs its own hypotheses verified.

## 8. Exact closure and outstanding physical work

The configuration reduction is complete: C_pair is equivalent to C_0, the
fibre has an explicit contraction, the compatibility restriction remains
rho_2 c_1(det F)=0, and the local presentation variables admit the contractible
pair resolution under its stated hypotheses. One may now remove R from the
minimal fundamental field list instead of assigning it an unproved physical
kinetic term. This selects the branch in which every physical datum descends.

The result does not yet construct the full reduced action, its constraints,
the variable-background hybrid propagator, global regulator or phase. Those
must be defined on C_0, or supplied with the coherent descent data (7)--(8).
An R-dependent physical interaction or Bott realization fails this chosen
branch unless that dependence is proved to be only a transported presentation.
The four negative DeWitt directions have not been classified as propagating
ghosts or gauge modes: that separate question still depends on the selected
time-evolution action and reduced constraints.
