# Compact initial constraints and a nontrivial finite-Grassmann construction

8 September 2026. New continuation of the foundation action and evolution
notes. The stationary body, graph, physical boundary groups, sourced PQ
module, matching coefficients and topology are retained. No previous report,
Card, canon or manuscript is edited. In particular this note does not replace
T3 by asymptotically flat space to evade a compact constraint.

**Results.** At each finite Grassmann degree the stationary T3 gravitational
constraint range has exactly four zero-mode conditions, with explicit
Fourier right inverses on their complement. The actual graph Gauss problem
has nine constant-base kernel conditions at generic Wilson angle; the
relative sourced PQ factor has none. Its inverse includes the endpoint
sigma charges and the corrected topological momenta. Arbitrary odd data
fail these tests. Nevertheless a concrete two-generator charged-Dirac
construction has nonzero local charge and backreaction, zero integrated
obstructions, and a nonresonant smooth bosonic particular solution. Its
initial data therefore satisfy the full constraint and corner hierarchy.
Nilpotency makes this an exact classical finite-Grassmann solution, not an
ordinary expectation-value stress tensor or an unrestricted real-body
nonlinear theorem.

## 1. The body and the grading convention

Use the exact reference of FOUNDATION_ACTION: Einstein metric eta on
R times T3, b=1, c=c_*, the compatible constant sigma, flat graph connections
with generic w=w_*, B=0, and Q=v(r)/sqrt(2) real with the actual positive
sources. The finite matching cancels the total vacuum energy and its first
two source-induced radius jets. The full static scalar functional is
stationary, including its natural source boundary equations. It is not
permitted to drop the source self energy or to add its minimized value
again while retaining Q.

Let the rectangular torus periods be 2 pi R_i. Bosonic Fourier momenta are
q_i=n_i/R_i. For a chosen spin structure the fermionic momenta are
k_i=(n_i+epsilon_i)/R_i, epsilon_i in {0,1/2}. Their differences are bosonic
momenta. A construction using k=0 explicitly uses the periodic spin
structure; the general construction below does not require changing a
previously chosen spin structure.

Use a finite Grassmann algebra with self-adjoint real generators theta_i
and an adjoint which reverses products. Thus

\[
 \zeta=i\theta_1\theta_2,\qquad \zeta^\dagger=\zeta,
 \qquad \zeta^2=0,\qquad \zeta\theta_1=\zeta\theta_2=0.
 \tag{1}
\]

Even fields have the stationary ordinary body plus even nilpotent
coefficients; odd fields have zero body. Positivity and causal signature
refer to the ordinary body. A nilpotent coefficient has no positive/negative
order relation analogous to an ordinary energy density.

At even degree n, nonlinear expressions involving already determined lower
degrees become known sources. The unknown new coefficient enters through
the same body-linearized operator. Source and constraint calculations use
the full bulk/boundary kinetic form and its physical neutral weights, not
independent charges for duplicate endpoint species.

## 2. Correct Gauss variables and the actual kernel

For S_mix=integral B wedge C3(F), write F=dt wedge e+f and B=B0 dt+beta.
The topological velocity term is

\[
 -\frac1{4\pi^2}\int\beta\wedge
  [\operatorname{Tr}e\wedge\operatorname{Tr}f
                            -3\operatorname{Tr}(e\wedge f)].
 \tag{2}
\]

Its derivative shifts the colour **canonical** momentum; the mechanical
electric momentum alone is not canonical. In this presentation Pi_B has
no velocity shift, but its constraint and generator are

\[
 \partial_a\Pi_B^a+Q_{PQ}+C_3(f)=0,
 \qquad G_{PQ}[\lambda]=\int\Pi_B^a\partial_a\lambda
                      -\int\lambda[Q_{PQ}+C_3(f)],
 \quad \lambda|_{ends}=0.
 \tag{3}
\]

Q_PQ is defined as the coefficient of delta B0 in the matter action. These
signs give delta B=d lambda and delta Q=i lambda Q. The C3 improvement
also generates the change of the colour canonical momentum under
beta->beta+d lambda. It is not supplied merely by replacing the colour
momentum in an old expression. Formula (3), the colour shift (2), and the
full boundary charges are retained in every degree-n source below.

Here is a coordinate-independent linear solver that also fixes the meaning
of the charge projection. Let R0 epsilon be the infinitesimal body gauge
variation of all bosonic spatial configurations, including sigma and the
PQ phase. Let M0 be their positive kinetic metric and define

\[
 \mathcal L=R_0^*M_0R_0.
 \tag{4}
\]

The adjoint is the weak bulk-plus-boundary adjoint. It includes the actual
independent K_s,K_l endpoint values, the sigma moment maps, and the imposed
relative-PQ zero endpoint parameters. With canonical momenta p, the
linearized constraint can be written R0* p+s=0, where s is the known
degree-n source in this convention. This avoids confusing an action-current
sign with the sign of a canonical gauge generator.

After the already specified kinetic identifications, the SM factor of (4)
on a base Fourier mode is

\[
 \mathcal L_{SM}(q)=|q|^2+A_0,\qquad A_0=d^\dagger d.
 \tag{5}
\]

d is the actual augmented graph differential with the eighteen sigma
coordinates. Its Robin form is generated by their positive metric, not
by an independently supplied boundary gauge kinetic term. At the generic
reference ker A0 has dimension nine: eight colour generators and one
electromagnetic generator, transported along the actual graph. Their
base-independent representatives are the only kernel of (5).
At an enhancement point the known graph kernel changes; the count nine
is not asserted there.

The PQ factor has Dirichlet gauge parameters and, in proper long-edge
coordinate y at b=1, its normalized positive operator is

\[
 A_{PQ,0}=-\partial_y^2+g_{5P}^2v(y)^2,
 \qquad \mathcal L_{PQ}(q)=|q|^2+A_{PQ,0}.
 \tag{6}
\]

It has no kernel. There is no extra condition setting the total relative-PQ
charge to zero: endpoint-identity parameters have no constant gauge mode,
and electric flux through the endpoints is allowed. The inhomogeneous source
condition on Q and the source contribution to charge flux still hold.

Consequently the necessary and sufficient linear Gauss range conditions are

\[
 \langle\epsilon_a,s(q=0)\rangle=0\quad(a=1,\ldots,9),
 \qquad \epsilon_a\in\ker A_0.
 \tag{7}
\]

This pairing integrates the bulk source and every endpoint contribution.
Fermion boundary currents are computed with the actual K and trace map;
the scalar canonical connection shifts and the physical Nambu factor must
also be included when using those variables. A zero bulk integral by itself
is not (7).

## 3. A spectral/Fourier pseudoinverse including boundary currents

Let e_j be an orthonormal eigenbasis of A0 with eigenvalues lambda_j>=0.
On the complement of (7), define

\[
 \mathcal L^+s=
 \sum_{q,j: |q|^2+\lambda_j>0}
 \frac{\langle e_j,s_q\rangle}{|q|^2+\lambda_j}
                          e^{iq\cdot x}e_j.
 \tag{8}
\]

Use the analogous sum with the strictly positive PQ spectrum for that
factor. The positive internal gap off the fixed kernel and the first
nonzero torus frequency make this a bounded inverse between the usual
weak form spaces. If s contains smooth endpoint currents, it is naturally
a functional on the graph H1 form domain: its coefficients in (8) include
the boundary evaluations. One can equivalently first use smooth collar
lifts of the inhomogeneous Robin data, then apply the L2 resolvent to the
remaining source. It is not correct to treat a boundary delta functional
as an ordinary L2 bulk density.

An explicit longitudinal solution of the degree-n constraint is

\[
 p_n=-M_0R_0\mathcal L^+s_n+p_n^{\perp},
 \qquad R_0^*p_n^{\perp}=0.
 \tag{9}
\]

Indeed R0* p_n=-(1-P_ker)s_n. The freely chosen divergence-free part is
not needed for existence and can be zero. This expression includes normal
electric flux and the induced sigma/phase momenta. It does not solve the
constraint by introducing an extra independent endpoint fermion.

At higher nilpotent degree the linear operator in (9) stays the body
operator. Products of lower-degree fields, the topological improvement and
frame/connection momentum shifts are moved to s_n with their actual signs.
If (7) fails, no choice of degree-n longitudinal momentum repairs it.
Some lower-degree homogeneous choices may affect later source projections;
that freedom is not a proof that all later projections vanish.

## 4. The four compact gravitational range conditions and their inverse

Use the convention K_ij=(dot gamma_ij-D_iN_j-D_jN_i)/(2N), and let
rho=T_nn, j_i=T_ni. The full geometric constraints are

\[
 {}^{(3)}R+K^2-K_{ij}K^{ij}=2\rho/M^2,
 \qquad D_j(K^j{}_i-\delta^j_iK)=j_i/M^2.
 \tag{10}
\]

The sign of the second equation follows also from the ADM constraint
-2 gamma_ij D_k pi^{jk}+p_I partial_i phi^I+...=0 with
pi^{ij}=M^2 sqrt(gamma)(K^{ij}-gamma^{ij}K)/2 in Einstein frame.

At the stationary body every base matter velocity/gradient vanishes and
the **complete** potential is stationary. Thus a new even scalar coefficient
does not contribute a linear term to rho or j_i. The internal real Q profile
does not change this conclusion: its first variation cancels only after its
source boundary term is retained. A new gauge momentum has no linear stress
on the zero-field-strength body. The new gravitational coefficients therefore
obey

\[
 Lh:=\partial_i\partial_jh_{ij}-\Delta\operatorname{tr}h=f_n,
 \qquad (Pk)_i:=\partial_jk_{ij}-\partial_i\operatorname{tr}k=t_{n,i},
 \tag{11}
\]

where f_n=2 rho_n/M^2 minus known lower-degree geometric terms and
t_n=j_n/M^2 minus the corresponding lower-degree momentum terms. All
fermionic derivative, polarization and endpoint stress terms belong to
these known sources. Canonical-to-mechanical shifts must be made before
identifying geometric K and stress; they cannot be ignored as a frame choice.

The necessary and sufficient conditions are exactly

\[
 \int_{T^3}f_n\,d^3x=0,\qquad
 \int_{T^3}t_{n,i}\,d^3x=0\quad(i=1,2,3).
 \tag{12}
\]

Necessity follows by periodic integration. Sufficiency follows from the
explicit following inverses, with zero mean chosen for the free zero modes:

\[
 h_{ij}=\delta_{ij}(-2\Delta)^{-1}f_n,
 \qquad W_i=\Delta^{-1}t_{n,i},
\]
\[
 k_{ij}=\partial_iW_j+\partial_jW_i
                              -\tfrac12\delta_{ij}\partial_aW_a.
 \tag{13}
\]

The trace of the last expression is one half div W, so Pk=Delta W=t_n.
Also L(delta u)=-2 Delta u=f_n. For q nonzero, the scalar multiplier in
(13) is 1/(2|q|^2), and W_q=-t_q/|q|^2. These are right inverses with a
stated kernel choice; no inverse is assigned to the zero Fourier mode.

For completeness the actual Frobenius Moore--Penrose symbols are explicit
too. Let P_q=|q|^2 I-q q^T. Then

\[
 (L^+f)_{ij}(q)=\frac{(P_q)_{ij}}{2|q|^4}f(q).
 \tag{14}
\]

For the momentum operator define

\[
 z(q)=\frac2{|q|^2}\left(I-\frac34\widehat q\widehat q^T\right)t(q),
 \qquad
 (P^+t)_{ij}(q)=-i\left[\tfrac12(q_i z_j+q_j z_i)
                                           -\delta_{ij}q\cdot z\right].
 \tag{15}
\]

Its verification is P P*=|q|^2(I+3 qhat qhat^T)/2; this is positive
and invertible for q nonzero. The spatial constraint symbols are therefore
onto at every nonzero Fourier mode. The only cokernel is the constant lapse
and the three constant translations. Periodic flat T3 has no additional
continuous rotational Killing vector fields. Homogeneous metric/extrinsic
curvature and the usual nonzero-mode free data remain undetermined.

This is the direct calculation for the present source problem. It is
consistent with the obstruction identified for compact gravity by
[Brill and Deser](https://doi.org/10.1007/BF01645610) and with the
Killing-charge solvability formulation of
[Hintz](https://arxiv.org/abs/2306.07715). Their vacuum results are not
being asserted without modification for every matter-coupled background;
equations (10)--(15) supply the required body calculation here.

## 5. Recursive admissibility is a condition, not automatic charge cancellation

At each even degree, equations (7),(12) are finite necessary and sufficient
range tests for the initial Gauss and gravitational constraints around this
body. Given them, (9),(13) give explicit corrections; residual gauge and
harmonic initial data can then be chosen in the usual linear gauge equations.
The gauge-fixed evolution still needs its actual boundary compatibility.
Solving an initial spatial divergence equation alone does not supply every
time-differentiated Robin or fermion trace condition.

In particular, choosing all higher bosonic initial coefficients zero is
usually wrong. The sourced amplitude boundary equation couples its normal
jet to beta=delta b. If a fermionic force immediately accelerates beta,
the second time derivative of that boundary equation requires the matching
normal jet of the amplitude. A zero amplitude datum can fail that corner
condition even though the integrated constraints have a solution. The
resolvent construction in section 7 avoids this problem by constructing the
smooth forced solution itself and taking its initial data.

A sharp counterexample to arbitrary odd admissibility needs only two
generators. Let u be a normalized positive-energy charged Dirac mode, with
nonzero unbroken electromagnetic charge q_em and energy E>0. Set

\[
 \Psi=(\theta_1+i\theta_2)u.
 \tag{16}
\]

Its integrated charge is 2 zeta q_em ||u||^2 and its integrated energy
coefficient is 2 zeta E ||u||^2, both nonzero. At degree two there is no
lower even gravitational quadratic term to cancel the latter. The new
degree-two fields enter only through (11), whose integral is zero. The
unbroken Gauss kernel likewise excludes the former. Thus these data do
not extend about this same compact stationary body. This is an algebraic
range failure; it does not assign a positivity ordering to zeta or assert
that every allowed fermion pair has positive nilpotent energy.

## 6. Explicit nonzero two-generator data in the actual charged carrier

Choose a quark electric-charge sector of the **complete physical charged
Dirac graph**, with q_em nonzero. It has no Majorana bilinear on that charged
sector. Its stationary internal self-adjoint operator D_Gamma has compact
resolvent and unbounded spectrum; the domain-preserving grading chi
anticommutes with it. Thus it has a strictly positive KK mass mu>0.
No numerical value of that mass is assumed or predicted.

On the D_Gamma^2=mu^2 spectral subspace the actual spatial Hamiltonian has

\[
 H_k=D_\Gamma-\chi\,\boldsymbol\sigma\cdot k,
 \qquad H_k^2=\mu^2+|k|^2,
 \qquad E_k=\sqrt{\mu^2+|k|^2}.
 \tag{17}
\]

Choose two positive-energy states in this same mass subspace and charge
sector at admissible distinct momenta k,l. Eigenvectors of the actual
augmented operator are smooth up to the endpoints and obey all its power
domain conditions. Their endpoint coordinates are their true traces; no
extra boundary mode is being chosen independently.

For transparency, in the periodic spin structure take k=0 and l nonzero.
Let u0 be a normalized D_Gamma eigenvector of eigenvalue mu, including an
aligned spin polarization. The normalized positive-energy state at l can
be chosen as

\[
 u_l=\frac{E_l+H_l}{\sqrt{2E_l(E_l+\mu)}}u_0,
 \qquad
 \langle u_0,u_l\rangle_{\rm graph}
                              =\sqrt{\frac{E_l+\mu}{2E_l}}>0.
 \tag{18}
\]

The graph inner product includes every physical positive boundary kinetic
weight. The vanishing expectation of chi in a nonzero mass eigenspace
proves the last equality. A general chosen spin structure uses two
admissible momenta instead; positive-energy projections have nonzero
overlap for a suitable aligned polarization. This follows from the positive
factor 1+(mu^2+k dot l)/(E_k E_l), which cannot vanish when mu>0.

Set the actual odd solution to

\[
 \Psi_1(t,x,r)=\theta_1u_k(r)e^{i k\cdot x-iE_k t}
                   +\theta_2u_l(r)e^{i l\cdot x-iE_l t}.
 \tag{19}
\]

Its adjoint is the true conjugate field. In an all-left/conjugate
presentation the paired charged components are supplied by that conjugation,
not by an independent same-charge Majorana excitation. Therefore all
nonzero quadratic source terms have only

\[
 (\Omega,\xi)=(E_l-E_k,l-k)
                  \quad\hbox{and}\quad(-\Omega,-\xi).
 \tag{20}
\]

There are no self terms, since theta_i^2=0. Charged Dirac mass terms and
their scalar variations have the same difference-frequency structure;
no independent charged psi psi Majorana source is allowed by the actual
electromagnetic symmetry. With the overlap in (18) real, the graph-integrated
electromagnetic density is explicitly

\[
 \rho_{em}(x,t)=2\zeta q_{em}
        \sqrt{\frac{E_l+\mu}{2E_l}}
                             \sin(l\cdot x-(E_l-\mu)t).
 \tag{21}
\]

Up to the chosen overall plane-wave normalization, this is nonzero locally
and has zero base integral. It is not a construction in which every
fermionic bilinear vanishes. The corresponding local longitudinal electric
response must be nonzero by Gauss's equation.

The strict spectral separation is

\[
 |E_l-E_k|<|l-k|,
 \qquad \delta:=|\xi|^2-\Omega^2>0.
 \tag{22}
\]

It follows by integrating the derivative p/E_p of the massive dispersion
along the segment from k to l; its norm is strictly less than one on that
compact segment. When k=0, delta=2 mu(E_l-mu)>0. The rational illustration
mu=3, |l|=4 gives E0=3, El=5, Omega=2 and delta=12. It checks the algebra
only; it is not an assignment of mass 3 to a measured or computed graph KK
level. Every source in (20) passes (7),(12), since xi is nonzero and the
body kernel representatives have no base dependence.

## 7. The smooth particular solution supplies compatible initial data

Use the same stationary bosonic operators as FOUNDATION_EVOLUTION_BOSON:
the completed gauge/sigma paired operators, sourced PQ block, coefficient
block and the coupled real-amplitude/radion form

\[
 a(q-\beta v_b',q-\beta v_b')+
                       \tfrac32M^2m_r^2\beta^2.
 \tag{23}
\]

All these internal physical operators are nonnegative in their retained
positive kinetic spaces at the selected reference. In the corresponding
compatible linear R_xi gauge the vector/ghost equations use their paired
nonnegative operators; the gauge time component is not being declared an
extra positive physical polarization. A source mode (20) therefore has
the uniquely invertible spatial problem

\[
 (A_{int}+|\xi|^2-\Omega^2)z_\xi=f_\xi,
 \qquad \|(A_{int}+\delta)^{-1}\|\leq\delta^{-1}.
 \tag{24}
\]

Inhomogeneous endpoint currents are included as weak form sources or by
the explicit smooth collar lifts already derived. A zero endpoint value
and prescribed normal first jet lifts Robin forcing; the complementary
value/derivative jets and finite sigma component lift the augmented A1
condition. Subtract the lift and apply (24). The result is smooth in the
fixed internal coordinates and obeys the actual coupled boundary equations.
The form (23) includes the radius/amplitude normal coupling rather than
imposing separate homogeneous Neumann data on q.

Multiplication by exp(i xi dot x-i Omega t), with its conjugate coefficient,
now gives a smooth forced bosonic solution at every finite time. All its
corner jets follow by differentiating that very solution. This is why
neither a speculative all-order jet assignment nor a generic zero initial
bosonic correction is needed in this explicit example.

The physical sources satisfy the complete weak linear Ward identity:
it follows by expanding the invariant action on the exact body and the
body Dirac solution (19), including its boundary equation and currents.
The gauge subsidiary field therefore obeys the homogeneous ghost equation.
On (20) its operator is A_ghost+delta>0; its only such mode is zero. Thus
the gauge-fixed solution just constructed obeys the physical Gauss and
boundary constraints, not merely the unconstrained vector wave equations.

Gravity is particularly explicit. The integrated fermionic Hilbert stress
on this base-independent body is conserved, including the boundary terms.
All first variations of the bosonic stress vanish at its stationary body.
In harmonic gauge the linearized Einstein equation is

\[
 \Box_\eta\bar h_{\mu\nu}=-2T_{\mu\nu}/M^2,
 \qquad \bar h_{\mu\nu}=h_{\mu\nu}-\tfrac12\eta_{\mu\nu}h.
 \tag{25}
\]

For (20) it has the smooth solution

\[
 \bar h_{\mu\nu,\xi}=\frac{2T_{\mu\nu,\xi}}{M^2\delta}.
 \tag{26}
\]

Stress conservation implies partial^mu bar h_mu nu=0. Hence (26) solves
the unreduced linearized equations and its initial values satisfy (10).
The lapse/shift perturbations and their time derivatives are those of
this same metric; they are not independently set to inconsistent values.
Equations (13)--(15) give alternative initial spatial representatives of
the same allowed range.

Finally put

\[
 Z=Z_0+\zeta Z_2,\qquad \Psi=\Psi_1,
 \tag{27}
\]

where Z2 is the real even coefficient supplied by (24),(26) and the other
linear blocks. Every term quadratic in Z-Z0 vanishes by zeta^2=0, and
every correction of the Dirac operator/domain acting on Psi1 vanishes by
zeta theta_i=0. The only nonzero bosonic nonlinear source is the degree-two
fermionic source already used. Therefore (27) solves the full selected
classical field and boundary equations over Lambda2 exactly. Its initial
data are the requested nonempty, nontrivial admissible constraint data.

The mixed Chern-character interaction is still part of the action. In this
example its body curvatures vanish and its first even corrections have
degree two, so C3(f) and the momentum shift (2) vanish by degree four. The
example tests no omitted nonlinear topological term by falsely setting its
coupling to zero; it simply has too few independent generators for that
interaction to contribute. Higher-degree constructions must retain it.

All fields in (27) have the original stationary ordinary body. The
backreaction is nonzero as a Grassmann coefficient, not a real classical
matter density or a quantum expectation value. The bounded harmonic mode
construction is not a global real-body stability theorem or a physical
particle-spectrum prediction.

## 8. A structured all-degree zero-mode lemma

There is also a useful range criterion for a general fixed finite number N
of generators. Give the i-th degree-one coefficient one base momentum k_i
such that no nonempty signed sum over distinct indices is zero:

\[
 \sum_{i\in I}\epsilon_i k_i\ne0
   \quad(\varnothing\ne I\subset\{1,\ldots,N\},\quad\epsilon_i=\pm1).
 \tag{28}
\]

For periodic spinors one explicit choice is k_i=B^i e1/R1, B>=3.
For another chosen spin structure, add its fixed half-lattice shift to
these momenta; the largest first component still dominates the sum of the
smaller ones and all half shifts. No topology or spin structure need be
changed to arrange a finite dissociated set.

Translation-invariant body differential operators, Fourier pseudoinverses
and internal collar lifts preserve these frequency supports. A Grassmann
monomial cannot repeat an index. Products add its distinct signed momenta,
and conjugation reverses their signs. Consequently every nonempty monomial
generated recursively from such data has nonzero base frequency. This
includes the higher-degree C3 terms, source-frame momenta and geometric
quadratic terms. Equations (7),(12) therefore hold at every degree, provided
the free recursive data and solutions are chosen in those same supports.

This proves an all-degree absence of the **range** obstruction for a
structured class. It does not alone construct every smooth corner hierarchy
or prove that every higher-degree forcing has the spacelike frequency gap
(22). The latter gap was established for the explicit two-mode example,
not for arbitrary sums of its frequencies. The general finite induction uses
the verified smooth forced solvers and compatible initial boundary data.
The example (27), and its embedding into any larger Grassmann algebra,
already establishes nonemptiness without these further assumptions.

## 9. Why asymptotic flatness is a different route

On R3, allowing the usual 1/|x| metric tail permits a Poisson solution of
(11) with nonzero integrated f. The boundary integral at spatial infinity
is its ADM charge instead of zero. Likewise a gauge charge can be balanced
by electric flux at infinity, subject to the specified gauge asymptotics.
That changes the phase space, allowed fields and boundary terms. It cannot
be used as a solution of (12) on the original torus. The compact construction
above needs no such change.

The remaining unrestricted question is the initial-data manifold and
nonlinear real-body evolution with arbitrary admitted excitations. This
note instead supplies exact compact range tests, constructive inverses,
an explicit counterexample to arbitrary odd data, and a genuine nonzero
finite-Grassmann solution within the selected stationary-body category.
