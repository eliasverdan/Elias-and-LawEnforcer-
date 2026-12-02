# Nonlinear constraints, gauge reconstruction and a nonstationary real body

8 September 2026. New successor for the selected action; no earlier artifact,
Card, canon or manuscript is changed. The signature is \((-+++)\), the base
spatial topology remains \(\mathbb T^3\), and the physical graph, independent
junction sigma, relative PQ field, sourced messenger, Wilson functional and
singlet coefficient fields are those of
[FOUNDATION_ACTION](FOUNDATION_ACTION_2026-09-07.md) and
[FOUNDATION_ACTION_GRAPH](FOUNDATION_ACTION_GRAPH_2026-09-07.md).

The action here is the selected leading two-derivative action \(S_2\).
Historical curvature-squared and higher-derivative matching coefficients are
perturbative EFT inputs, not additional exact equations in this theorem.
Varying an \(R^2\) or Weyl-squared term literally would change the metric
equation and can invalidate the Bianchi-I reduction below.

**Results.** There is a local algebraic construction of the full nonlinear
Einstein constraints using seven coefficient coordinates already in the
action. Together with the positive gauge-orbit form, this gives an open
family on the Einstein/Gauss constraint surface away from its stationary
singular stratum. It does not automatically supply every internal boundary
corner condition. Separately, an explicit balanced colour-flux Bianchi-I
family solves the complete classical bosonic equations and every actual
endpoint condition, with nonzero ordinary gauge stress and evolving metric.
That family is an exact restricted sector, not an unrestricted nonlinear
boundary theorem.

The gauge analysis distinguishes temporal reconstruction, a local unitary
sigma presentation, and Lorenz reduction. Their boundary conditions cannot
be combined indiscriminately. The final section states exactly what finite
Grassmann triangularity does, and does not, remove from the coupled proof.

## 1. The actual gauge group and local reconstruction

At the junction let
\[
 K=K_s\times K_l,\qquad H=G_{\rm diag},\qquad
 \mathfrak k=\mathfrak h\oplus\mathfrak m,\qquad
 (\dim\mathfrak k,\dim\mathfrak h,\dim\mathfrak m)=(30,12,18).
 \tag{1}
\]
The physical endpoint gauge values are the independent \(K_s,K_l\) values,
not just \(H\). The other geometric reductions retain their stated endpoint
groups. The relative PQ gauge transformations are the actual maps equal to
the identity at both ends; their infinitesimal parameter vanishes there.
No gauge condition changes that group or its fixed source trivializations.

For a smooth connection on a finite slab, temporal gauge is constructed by
the ordinary matrix ODE along each time line. In the convention
\(A^g=g^{-1}Ag+g^{-1}dg\), solve
\[
 \partial_tg=-A_tg,\qquad g(t_0)=1 .
 \tag{2}
\]
At a reduced endpoint \(A_t\) takes values in its allowed algebra, so \(g\)
stays in its allowed group. For PQ, \(B_t=0\) at the ends makes the endpoint
gauge transformation stay the identity. The construction works on a fixed
bundle, using its time transport; a global trivialization of the spatial
bundle is unnecessary. All connections, sigma fields, source maps and
charged fields must be transformed together.

Temporal gauge does not also impose \(\Sigma=H\). In this gauge the physical
sigma velocity is retained, and the connection is reconstructed from its
electric field by its actual first-order evolution equation. With
\(F_{ta}=\partial_tA_a\), the curvature evolution and Bianchi equation give
\[
 \partial_t\{F_{ab}-(dA+A\wedge A)_{ab}\}=0 .
 \tag{3}
\]
Thus the spatial curvature-defining constraint is preserved if imposed
initially. This is a reconstruction identity, not a Sobolev estimate on
arbitrary approximate fields. The covariant version retains \(D_t\) and the
corresponding adjoint transport.

The sigma can instead be put into a local unitary presentation. Near the
reference section choose a smooth lift \(U\) of \(K/H\), and apply a gauge
transformation with endpoint value \(U^{-1}\). A small lift can be extended
into disjoint collars by exponentiating a cutoff times its logarithm, equal
to the identity away from the endpoint. This is a local construction on a
chosen bundle/chart. An arbitrary sigma section need not have a single
global lift or a global unitary gauge.

After this transformation the sigma is represented by \(U=1\), but its
covariant velocity is \(P_{\mathfrak m}A_t\), and its spatial derivative is
\(P_{\mathfrak m}A_i\). The eighteen physical sigma directions have moved
into the connection and boundary equation. Imposing full \(A_t=0\) as an
additional condition would remove that physical covariant velocity, unless
it happened to vanish. The conditions are not two harmless independent
choices of gauge.

## 2. Why full normal gauge cannot accompany unitary sigma and Lorenz gauge

In unitary presentation the residual junction parameter satisfies
\[
 \epsilon_{\mathfrak m}|_J=0,\qquad
 \epsilon_{\mathfrak h}|_J\ \hbox{free}.
 \tag{4}
\]
A local Lorenz reduction can use \(P_{\mathfrak h}A_n=0\). Preserving it
gives the Neumann-type condition
\(P_{\mathfrak h}D_n\epsilon=0\). It must leave \(A_n^{\mathfrak m}\) free.
Requiring that component also to vanish would add
\[
 \epsilon_{\mathfrak m}|_J=0,\qquad
 (D_n\epsilon)_{\mathfrak m}|_J=0
 \tag{5}
\]
to the same gauge-wave components. This is an overdetermination.

For a concrete Abelian linear control, a gauge function on an interval
solving the homogeneous wave equation with Dirichlet values may have
\(\epsilon=\sin(\pi r/L)\cos(\pi t/L)\). It satisfies the Dirichlet
condition but not a homogeneous normal-derivative condition. Imposing both
cannot preserve this ordinary residual solution, and cannot solve a generic
inhomogeneous gauge-reconstruction problem.

With Lorenz function \(\chi\), variation of the gauge-fixing term with
respect to the free broken \(A_n\) gives
\(\chi_{\mathfrak m}|_J=0\). The tangential physical condition remains
\[
 P_{\mathfrak k}(\epsilon_v(g_5^2\ell)^{-1}F_{r\mu})
       +\mathcal B P_{\mathfrak m}A_\mu=0
 \tag{6}
\]
in the chosen parallel unitary chart, with the actual weights and source
conventions understood. The residual \(H\) normal gauge gives the
complementary Neumann-type subsidiary condition through the normal field
equation and boundary Ward identity. One must derive that identity from the
same reduction; one cannot append a second independent Dirichlet condition
for \(\chi_{\mathfrak h}\).

At a purely geometric reduction the forbidden parameter values are
Dirichlet, while an allowed normal gauge gives the corresponding allowed
Neumann condition. For relative PQ, the parameter is Dirichlet at both ends
and the free normal potential supplies \(\chi_{\rm PQ}=0\); it supplies no
additional ghost Neumann condition. These statements agree with the local
plain-Lorenz analysis in
[FOUNDATION_EVOLUTION_BOSON](FOUNDATION_EVOLUTION_BOSON_2026-09-07.md),
sections 5–6. The boundary \(R_\xi\) Gaussian complex is a different gauge
choice with its own sigma mixing and Robin ghost.

Correct component counting alone does not prove the mixed unitary/Lorenz
boundary operator has the desired estimate. In particular (6) still mixes
the normal and tangential potential components. A fixed current map is not
a license to replace it by an ordinary independent Robin problem. The
companion nonlinear boundary analysis treats an augmented Coulomb slice
and its actual gauge-orbit form; its potential regularity estimate must not
be inferred merely from (4).

The general maximally dissipative wave theorems of
[Kreiss, Reula, Sarbach and Winicour](https://arxiv.org/abs/0807.3207)
require a reduction and boundary system in their class. They do not by
themselves establish that the present dynamical sigma boundary belongs to
that class.

## 3. Full nonlinear Gauss constraints at a fixed configuration

Fix a smooth spatial configuration \(q\), with positive \(b\), the complete
graph and natural spatial endpoint conditions. Let \(R_q\epsilon\) be the
infinitesimal gauge-orbit tangent of **all** its charged variables: bulk
connections, junction sigma and PQ messenger. Let \(\mathsf M_q\) be their
positive velocity pairing from the selected action. On the space of actual
gauge parameters put
\[
 \mathfrak l_q(\epsilon,\eta)
   =\langle R_q\epsilon,\mathsf M_qR_q\eta\rangle,\qquad
 L_q=R_q^*\mathsf M_qR_q .
 \tag{7}
\]
The weak pairing includes the sigma integral on the base and its actual
endpoint charge. It is not an integral over fictitious additional bulk
matter. Geometric forbidden parameter values and both relative PQ values
are essential boundary conditions. The allowed normal boundary conditions
of \(L_q\) follow from this form. Thus (7) is a constraint-solving elliptic
operator; it is not obtained by copying an unrelated Lorenz ghost domain.

Its kernel is exactly the infinitesimal stabilizer:
\[
 \ker L_q=\{\epsilon:\ D_A\epsilon=0,\ 
                    \epsilon\cdot\Sigma=0,\ \epsilon\cdot Q=0\}.
 \tag{8}
\]
For the stationary reference this contains the previously identified nine
unbroken modes. The relative PQ parameter has no constant mode because it
vanishes at both ends. At configurations with no infinitesimal stabilizer,
the form has a strictly positive lowest eigenvalue on the compact graph
over the compact base. It is coercive on the parameter \(H^1\) space,
including its boundary traces, and solves arbitrary form-dual sources.

The mixed term is retained. In the anti-Hermitian curvature convention of
the action, with
\[
 C_3(F)=\frac{(\operatorname{Tr}F)^2-3\operatorname{Tr}(F\wedge F)}
                    {8\pi^2},\qquad S_{\rm mix}=\int B\wedge C_3(F),
 \tag{9}
\]
its canonical one-form shifts the colour momentum, while the chosen
presentation leaves the PQ momentum mechanical. The PQ Gauss equation
contains \(+C_3(f)\), with \(f\) the spatial curvature. Hence, in mechanical
momentum variables, the full weak constraint has the affine form
\[
 R_q^*p+s_{\rm mix}(q)=0 .
 \tag{10}
\]
The sign convention for \(R_q^*\) is fixed here by (10); the explicit PQ
component is the previously derived
\(\partial_a\Pi_B^a+\mathcal Q_{\rm PQ}+C_3(f)=0\).
No assertion that the mixed term is absent is hidden in this notation.

Given a trial momentum \(p_*\), define
\[
 s=R_q^*p_*+s_{\rm mix}(q),\qquad
 p=p_*-\mathsf M_qR_qL_q^{-1}s .
 \tag{11}
\]
Then (10) holds exactly. When there is a stabilizer, replace the inverse by
the inverse on its orthogonal complement and require \(s\) to annihilate
that kernel. The endpoint sources are permitted form-dual sources in this
formula. The usual smooth elliptic regularity follows after the prescribed
boundary source lift, not from treating a boundary delta as an \(L^2\)
function. Positivity and the gap make this construction locally continuous,
and smooth at adequate classical regularity, within a fixed irreducible
stratum.

Nonempty irreducible configurations exist without changing the physical
group. For example keep the reference near every endpoint, and choose
interior curvature values whose common Lie centralizer is zero in each
semisimple bulk factor. They can be realized in disjoint small interior
balls by smooth connection perturbations. A covariantly constant parameter
commutes with each such curvature and therefore vanishes in those factors.
The remaining long abelian parameter acts nontrivially on the junction
sigma when the short parameter is zero, so (8) removes it as well. The PQ
Dirichlet condition removes its constant parameter. This argument concerns
the connected infinitesimal stabilizer; it does not assume the absence of
discrete gauge identifications.

Natural spatial data can be parameterized by their actual endpoint jets.
Given the allowed tangential values, sigma and normal connection value, the
conormal equation fixes the allowed first normal derivatives of \(A_i\).
Forbidden tangential values remain fixed. The messenger equation similarly
fixes its covariant normal derivative to the fixed source. Disjoint smooth
collar lifts implement these finite jet conditions. This gives a nonempty
space of primary natural data on which (11) can be used. It is not yet the
full time-generated corner hierarchy.

## 4. An algebraic solution of all nonlinear Einstein constraints

Use Einstein variables. Among the existing coefficient coordinates choose
seven, denoted \(c^A\); all other fields and their initial velocities are
temporarily regarded as specified. At fixed \(b>0\), their target pairing is
\[
 \langle u,v\rangle_c=G_{AB}u^Av^B,\qquad
 G_{AB}=M_F^2b^{-1}\delta_{AB}.
 \tag{12}
\]
Let \(\gamma\) be the spatial metric and
\(K_{ij}=+\tfrac12\mathcal L_n\gamma_{ij}\). Set
\(v^A=n(c^A)\), \(e_i^A=\partial_i c^A\), and
\(H_{ij}=\langle e_i,e_j\rangle_c\). Assume that the three \(e_i\) are
linearly independent at every point. A unit vector \(N\), orthogonal to
their span, is selected smoothly on the local data patch.

Write the energy and momentum of every part other than these seven
velocities as \(\rho_{\rm rest}\) and \(j_i^{\rm rest}\). The former includes
their spatial-gradient energy, the full selected potential, all graph
energies and every source/counterterm once. Thus
\[
 \rho=\rho_{\rm rest}+\tfrac12\langle v,v\rangle_c,\qquad
 j_i=j_i^{\rm rest}+\langle v,e_i\rangle_c .
 \tag{13}
\]
The mixed topological term is metric independent as an action term. Its
mechanical fields and their Gauss solution still contribute their ordinary
kinetic stress; no canonical shift is mistaken for extra energy.

Define the required coefficient momentum by
\[
 s_i=M^2(D^jK_{ij}-D_i\operatorname{tr}K)-j_i^{\rm rest},\qquad
 v_\parallel=e_iH^{ij}s_j .
 \tag{14}
\]
Then \(\langle v_\parallel,e_i\rangle_c=s_i\) and
\(\|v_\parallel\|_c^2=s_iH^{ij}s_j\). Let \(v_\perp^{\rm free}\) be any
chosen vector orthogonal to all \(e_i\) and to \(N\). Put
\[
 \begin{split}
 \mathcal D={}&M^2\{R_\gamma+(\operatorname{tr}K)^2-|K|_\gamma^2\}
       -2\rho_{\rm rest}-s_iH^{ij}s_j
       -\|v_\perp^{\rm free}\|_c^2,\\
 v={}&v_\parallel+v_\perp^{\rm free}+\sigma\sqrt{\mathcal D}\,N,
       \qquad \sigma=+1\ \hbox{or}\ -1 .
 \end{split}
 \tag{15}
\]
On the strict patch \(\mathcal D>0\), these formulas solve the momentum
constraint and
\[
 R_\gamma+(\operatorname{tr}K)^2-|K|_\gamma^2=2\rho/M^2
 \tag{16}
\]
pointwise and exactly. The seven coefficients are gauge singlets, so this
last correction of their velocities changes no gauge Gauss constraint.

The hypotheses have an explicit realization on the original torus. With
periods \(2\pi R_a\), use six small coefficient displacements
\[
 c^{2a-1}-c_*^{2a-1}=A\cos(x^a/R_a),\qquad
 c^{2a}-c_*^{2a}=A\sin(x^a/R_a),\qquad a=1,2,3,
 \tag{17}
\]
and keep the seventh component spatially constant. Then
\[
 H_{ij}=\frac{M_F^2A^2}{bR_i^2}\delta_{ij}>0,
 \tag{18}
\]
and the normalized seventh coordinate is an available \(N\). These are
ordinary periodic scalar functions; no scalar winding identification or
new field is introduced. Choose \(\gamma\) flat and
\(K=(\tau/3)\gamma\), with a sufficiently large fixed nonzero \(|\tau|\).
The first term in (15) is \(2M^2\tau^2/3\). On a compact slice all the
remaining smooth terms are bounded, so \(\mathcal D\) has a positive
margin for a sufficiently large \(|\tau|\).

The rank and positive-radicand conditions are open. Perturbing the seed
data in sufficiently high regularity, and using (14)–(15), therefore gives
an open family relative to this parameterization of the nonlinear
Einstein constraint surface. Small variations of the first six
coordinates preserve their immersion; a projected and normalized seventh
vector supplies \(N\) on the same patch. Coupled with an irreducible patch
of (11), this supplies full Einstein/Gauss constraint data.

This is a local algebraic construction with freely supplied coefficient
velocities and an expanding or contracting background. It is not a
prediction of those velocities, and not a chart through the stationary
point \(A=\tau=v=0\). At that point both the rank assumption and the
Hamiltonian velocity derivative fail, consistently with the compact KID
obstructions in
[FOUNDATION_COUPLED_CONSTRAINTS](FOUNDATION_COUPLED_CONSTRAINTS_2026-09-08.md).
The construction also loses the derivatives of the free metric that occur
in \(R_\gamma\); it is stated for smooth data, or with those derivatives
included in the seed norm, rather than as an optimal equal-regularity
Sobolev chart.

For comparison, the primary conformal treatment of scalar constraint data,
[Choquet-Bruhat, Isenberg and Pollack](https://arxiv.org/abs/gr-qc/0610045),
requires conditions depending on the scalar data, potential and mean
curvature. It provides no universal arbitrary-data theorem at the
stationary torus. Equations (14)–(18) are a direct construction adapted to
the many scalar coordinates already selected here.

## 5. Constraint data are not automatically compatible boundary data

Equations (11),(15) solve the Gauss and Einstein constraints. The primary
natural boundary conditions and their first admissible velocity conditions
still have to be imposed. Every higher time derivative of the field
equations generates another corner relation for a smooth solution.

For example, retaining the real sourced messenger and \(b=b(x,t)\), the
actual condition is
\[
 \epsilon v_r=\sqrt2L_0bJ_v .
 \tag{19}
\]
If an initial profile is the static profile at \(b=1\), its initial
velocity vanishes, and another excited field makes \(b_{tt}\ne0\), the
second-time corner condition need not hold: the initial bulk wave equation
can give \(v_{rtt}=0\), while (19) requires
\(\epsilon v_{rtt}=\sqrt2L_0J_vb_{tt}\).
The first two constraints do not correct this discrepancy.

Finite collections of endpoint jets admit collar lifts, but an infinite
compatible analytic jet sequence cannot be inferred from smooth Borel
extension, and a generic smooth Borel jet need not have any positive
analytic radius. Conversely analytic existence from an extended-edge
Cauchy problem preserves a boundary identity only if every time Taylor
coefficient of that identity actually vanishes. Assuming those infinitely
many equations without a nonempty realization would not establish a useful
full initial-boundary theorem.

The next section gives a nonempty analytic realization by solving the
actual equations in an invariant sector. It does not assert that the open
constraint family in section 4 already satisfies the entire corner tower.

## 6. An exact real colour-flux and gravity family in the same action

### 6.1 Fields, topology and normalization

Keep \(b=1,c=c_*\), the selected generic weak Wilson invariant and the
compatible covariantly constant sigma. Keep the exact real sourced profile
\(Q=v_*(r)/\sqrt2\), including its actual endpoint sources. Set the relative
PQ connection \(B=0\) and all odd fields to zero. These choices are checked
below against every omitted field equation; they are not assumed to remain
consistent in an arbitrary gauge background.

Choose a diagonal Bianchi-I Einstein metric, which here is also Jordan:
\[
 ds^2=-dt^2+a_1(t)^2(dx^1)^2+a_2(t)^2(dx^2)^2+a_3(t)^2(dx^3)^2 .
 \tag{20}
\]
All \(a_i>0\), and each \(x^i\) has its original fixed period \(\ell_i\).
In the common colour algebra use Hermitian generators
\[
 T_e=\operatorname{diag}(1,1,-2),\qquad
 T_m=\operatorname{diag}(1,-1,0),\qquad
 \operatorname{Tr}T_e^2=6,\quad
 \operatorname{Tr}T_m^2=2,\quad
 \operatorname{Tr}(T_eT_m)=0 .
 \tag{21}
\]
All their commutators vanish and both traces vanish. With a curvature
convention in which these are real Hermitian colour components, take on
both graph edges
\[
 F=\frac{q_ea_1}{a_2a_3}\,dt\wedge dx^1\,T_e
                  +q_m\,dx^2\wedge dx^3\,T_m,\qquad
 6q_e^2=2q_m^2,\qquad q_m\ne0 .
 \tag{22}
\]
The common colour connection is independent of the graph coordinate,
commutes with the weak Wilson connection, and uses the diagonal colour
identification at the junction. Its internal conormal curvature is zero.
Here \(F\) denotes Hermitian physical components; the anti-Hermitian
curvature in (9) is \(F_A=-iF\). The vanishing trace invariants below are
unchanged by this convention conversion.

The magnetic connection is global as a connection on
\(E_3=\mathcal L\oplus\mathcal L^{-1}\oplus1\), with
\[
 q_m\ell_2\ell_3=2\pi n,\qquad n\in\mathbb Z\setminus\{0\}.
 \tag{23}
\]
Local vector potentials are joined by the corresponding colour torus gauge
transitions. No single periodic magnetic vector potential is asserted.
\(\det E_3=1\), and the weak bundle may be taken trivial. Thus the faithful
SM determinant class is zero and the carrier compatibility condition is
satisfied. On \(\mathbb R\times\mathbb T^3\), the line class is pulled back
from \(dx^2\wedge dx^3\), so its square vanishes. The full colour bundle has
no added degree-four characteristic class. The two Cartan generators are
globally parallel adjoint sections of this reduction. The electric flux
need not obey the magnetic cocharacter quantization in classical initial
data; (22) fixes its magnitude.

Let \(\kappa_c>0\) denote the sum of the actual two colour kinetic
coefficients at \(b=1\), expressed in the trace normalization of (21).
If both restrictions of the selected bulk invariant forms are
\(\operatorname{Tr}\), it is
\(\kappa_c=L_0/g_{5,l,c}^2+(sL_0/4)/g_{5,s,c}^2\); any declared embedding
index is included in this definition. The four-dimensional term is
\(-\kappa_cb\,\operatorname{Tr}(F_{\mu\nu}F^{\mu\nu})/4\).
Its common \(b\) factor follows directly from the selected fixed-dimensional
five-dimensional couplings and the four-dimensional conformal invariance
of the gauge kinetic contraction. No continuum running prescription enters
this classical normalization.

### 6.2 Every scalar and PQ source really vanishes

The orthonormal electric and magnetic amplitudes are respectively
\(q_eT_e/(a_2a_3)\) and \(q_mT_m/(a_2a_3)\). Consequently
\[
 \operatorname{Tr}(F_{\mu\nu}F^{\mu\nu})
       =\frac{2(2q_m^2-6q_e^2)}{a_2^2a_3^2}=0,\qquad
 \operatorname{Tr}(F\wedge F)=0,\qquad \operatorname{Tr}F=0 .
 \tag{24}
\]
The middle identity uses the orthogonality in (21); the electric and
magnetic two-forms are individually simple. Therefore \(C_3(F)=0\)
pointwise in the full spacetime. The mixed PQ equation and its boundary
currents vanish with \(B=0\); the colour equation obtains no \(dB\) current.
This checks both the Gauss component and the Wilson/normal PQ component,
not just a spatial integral of the topological charge.

The radius derivative of each gauge term is proportional to the first
invariant in (24), and hence vanishes separately on each edge. Its stress
is nevertheless nonzero. The selected counterterm, source energy and other
potential values still cancel at \(b=1,c=c_*\), and their first variations
still vanish there: all those fields have zero base derivatives, so this
pointwise assertion does not require a flat base metric. The retained
messenger profile solves its unchanged internal massive equation and
source boundary condition for every metric (20).

Colour acts in the diagonal stabilizer of the sigma and commutes with the
weak Wilson block. Thus \(D_\mu\Sigma=0\), the sigma torque vanishes, and
the fixed Wilson invariant remains at its supplied minimum. No flavour
coefficient is sourced by an odd field, because the odd field is zero.
The colour gauge kinetic input has no new coefficient-field dependence.
All other parent gauge components have zero current: the Cartan equations
commute, and the local connection and curvature lie in their Cartan
subalgebra. Every conormal endpoint equation is satisfied because
\(F_{r\mu}=0\), and the complete geometric endpoint reductions admit the
same colour algebra.

### 6.3 Maxwell equations and the exact Einstein ODE

The magnetic Bianchi equation holds by constant \(q_m\). For the electric
component,
\[
 \sqrt{-g}\,F^{t1}=-q_eT_e ,
 \tag{25}
\]
so the Maxwell equation holds for arbitrary positive functions \(a_i(t)\).
The non-Abelian equation reduces exactly to this equation because all
commutators vanish. Neither spatial compactness nor the magnetic transition
functions change the local equation or its conserved flux.

The total nonzero ordinary stress is diagonal. With the normalization
above,
\[
 \rho=\frac{\kappa_c(6q_e^2+2q_m^2)}{2a_2^2a_3^2}
      =\frac{2\kappa_cq_m^2}{a_2^2a_3^2}>0,\qquad
 (p_1,p_2,p_3)=(-\rho,\rho,\rho).
 \tag{26}
\]
There is no Poynting momentum. Its trace is zero and
\(\dot\rho=-2(H_2+H_3)\rho\), where \(H_i=\dot a_i/a_i\).
The full Einstein equations reduce to
\[
 \dot a_i=H_ia_i,\qquad
 \dot H_i=\frac{p_i}{M^2}-(H_1+H_2+H_3)H_i ,
 \tag{27}
\]
with the single Hamiltonian condition
\[
 H_1H_2+H_1H_3+H_2H_3=\rho/M^2 .
 \tag{28}
\]
The homogeneous momentum constraints vanish. If the difference between the
two sides of (28) is \(\mathcal C\), direct differentiation of (26)–(27)
gives
\[
 \dot{\mathcal C}=-2(H_1+H_2+H_3)\mathcal C .
 \tag{29}
\]
Thus (28) is preserved and the remaining \(00\) Einstein equation follows.
The scalar curvature is zero, as required by the traceless stress. This
also checks the Jordan \(M^2R_J/2\) term in the \(b\) equation, rather than
checking only the Einstein-frame gauge variation.

For example choose any positive \(a_i(t_0)\), a nonzero integer \(n\) in
(23), the balanced electric flux, and
\(H_1=H_2=H_3=\sqrt{\rho(t_0)/(3M^2)}\) initially. Equations (27) are an
analytic finite-dimensional ODE on \(a_i>0\), and have a unique analytic
solution on a nonzero time interval. The anisotropic pressures immediately
make the directional expansion rates different. No arbitrary analytic
corner tower is assumed: the complete fields just verified solve the
actual graph equations and boundary identities for every time in this
interval.

This proves a nonstationary, nonzero-stress, ordinary real bosonic solution
of the selected action on the original spatial topology. It is an embedded
Abelian sector of the existing colour group, with a fixed magnetic flux
sector; it adds no Maxwell field. It does not prove generic non-Abelian
smooth evolution, a perturbative neighbourhood of the fixed-volume
zero-flux vacuum, late-time stability, or an observed cosmology.

## 7. Subsidiary equations and the remaining reconstruction theorem

For smooth exact solutions of the matter equations, the gauge Ward
identity relates the divergence of each total current to the matter
Euler–Lagrange equations. At a junction it includes the sigma equation and
the allowed conormal equation; the Wilson bulk and endpoint variations are
both retained. The mixed term contributes the canonical shift and the
\(C_3\) term in (9)–(10). Its extra colour boundary term vanishes because
the tangential relative \(B\) vanishes, not because the mixed bulk coupling
was removed.

In temporal gauge these identities propagate the bulk Gauss constraints
and the junction charge condition, once the spatial field equations,
natural boundary conditions and matter equations hold. In a consistent
Lorenz reduction they give a homogeneous wave equation for the gauge
constraint, with the complementary boundary conditions appropriate to
that same reduction. Formula (3), the spatial Bianchi identity and the
gauged Maurer–Cartan defining relations complete the curvature/sigma
subsidiary system. None can be used as an identity for an unconstrained
approximation without estimating its constraint errors.

The metric sees the **integrated** graph and source stress. Base
diffeomorphism invariance of the full reduced action, including boundary
sources once, gives \(\nabla^\mu T_{\mu\nu}=0\) on its matter equations.
Harmonic reduction therefore gives the usual homogeneous equation
\[
 \Box_g C_\mu+\operatorname{Ric}_{\mu\nu}C^\nu=0
 \tag{30}
\]
up to the sign convention for the definition of \(C\). Initially solved
Einstein constraints and harmonic gauge data give zero Cauchy data for
this equation. There is no artificial boundary for the four-dimensional
metric at an internal graph endpoint. This is the reduced four-dimensional
Noether statement, not an imposed five-dimensional Einstein truncation.

These arguments establish implications for smooth solutions and specify
what a valid construction must preserve. A convergent full approximation
still requires estimates for transported differences, gauge reconstruction
and moving natural domains, with the error form of (3),(30) and Gauss.
The single-solution energy estimate cannot replace those estimates.
This separation between reduction, constraints and physical solutions is
also explained by
[Friedrich and Rendall](https://arxiv.org/abs/gr-qc/0002074); their
boundary-free discussion supplies no missing graph trace theorem.

## 8. What finite Grassmann triangularity actually removes

Let \(\Lambda_N\) be a fixed finite Grassmann algebra. An ordinary bosonic
body \(z_\varnothing\) has degree zero, while a genuinely odd spinor has no
degree-zero part. Expand
\[
 z=z_\varnothing+\sum_{\substack{I\ne\varnothing\\ |I|\ {\rm even}}}
                 \theta_I z_I,\qquad
 \Psi=\sum_{\substack{I\\ |I|\ {\rm odd}}}\theta_I\psi_I .
 \tag{31}
\]
All inverse metrics, matrix exponentials, source maps and positive-domain
coefficients have exact finite expansions about the body. Their body must
lie in the selected positive stratum.

At each positive even degree, the new coefficient solves the bosonic
linearization about \(z_\varnothing\). A fermionic stress term of that
degree is a product of two positive odd degrees, both strictly smaller.
Its derivative of an odd coefficient is therefore part of known forcing.
At each odd degree, the new coefficient solves the Dirac equation on
\(z_\varnothing\); every positive-even coefficient multiplying a spinor has
lower degree than the new total degree. The same counting applies to the
nonlinear natural domain and its affine trace defect. Schematically,
\[
 E_B'(z_\varnothing)z_I=f_I(\hbox{lower degrees}),\qquad
 D(z_\varnothing)\psi_I=g_I(\hbox{lower degrees}).
 \tag{32}
\]

Consequently a finite, smooth, strictly odd classical theory does not
require the same top-degree simultaneous metric/spinor prolongation as a
generic **commuting** spinor treated as ordinary matter. At each stage the
derivative-containing fermion stress is known, not a new highest unknown.
This is a real simplification, not a positivity claim for nilpotent stress.
It fails for a nonzero commuting spinor body, for an unbounded or infinite
Grassmann completion without additional convergence estimates, and for
claims about ordinary quantum expectation values.

The simplification has precise analytical hypotheses. First construct the
ordinary nonlinear bosonic body. The companion
[FOUNDATION_NONLINEAR_FERMION](FOUNDATION_NONLINEAR_FERMION_2026-09-08.md)
supplies the smooth forced Dirac equation, including affine traces, on its
positive compatible variable bodies. Its common-domain and jet argument
goes beyond the earlier stationary resolvent. The remaining unrestricted
smooth input is the forced, variable-body **bosonic** linearization on its
actual coupled gauge/sigma/PQ/gravity domain. Gauge and gravitational
constraints and compatible initial jets are still required at every
degree. Sources generated by lower degrees must belong to those proven
smooth source classes. Finite induction terminates once these hypotheses
hold, but does not create them.

The balanced-flux solution in section 6 supplies a nonempty analytic
ordinary body with all exact endpoint identities. The earlier
two-generator construction supplies a different, fully coupled nilpotent
family about the stationary body. Neither result by itself proves the
unrestricted smooth nonlinear theorem for arbitrary bosonic data.

## 9. Reviewable status

The following statements are now constructive: local temporal gauge
reconstruction preserving the actual endpoint group; the mixed residual
boundary condition count after unitary sigma gauge; positive-form Gauss
inversion on its correct stabilizer stratum; the pointwise nonlinear
Einstein constraint formulas (14)–(18); and the exact nonstationary real
colour-flux family (20)–(29).

Still required for the unrestricted classical result are a full compatible
initial-data construction at the claimed Sobolev regularity, a constrained
approximation and transported difference estimate on the nonlinear
gauge/sigma domain, the variable-body bosonic forced tangent operator
needed by (32), and
a common constraint propagation argument for the resulting solutions.
An analytic conditional continuation theorem is useful only with its
actual analytic compatibility class stated; the explicit family above
shows one such nonempty class without proving it open in general data.

Independent inline rational verification passed 25 finite controls:
Cartan trace/cocharacter identities, the immersion Gram matrix and
coefficient momentum/energy formulas, Bianchi-I stress conservation and
constraint transport at three rational tuples, and finite-degree
triangularity. These checks test the displayed algebra; the analytic ODE
and constraint arguments above supply the corresponding continuum proof.
They are separate from the root pass's combined checker.
