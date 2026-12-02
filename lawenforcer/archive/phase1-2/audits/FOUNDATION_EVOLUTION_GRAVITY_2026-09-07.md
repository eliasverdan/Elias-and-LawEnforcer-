# Coupled gravity evolution: a sourced continuum sector and the fermionic boundary

7 September 2026. New derivation for the selected two-derivative action in
[FOUNDATION_ACTION](FOUNDATION_ACTION_2026-09-07.md), with signature (-+++).
Earlier notes, the Card and the canon are unchanged. This note proves a local
classical evolution result for an exact invariant sector, retaining its entire
messenger interval. It also derives a useful removal of apparent fermion
derivative loss from the coefficient equations. It does not prove evolution of
the unrestricted interacting gauge/fermion boundary system or quantum closure.

The distinction matters: positivity of F and K, an invertible finite Legendre
matrix, and a prescribed-background Dirac propagator are necessary ingredients;
they are not by themselves a coupled Einstein--Dirac existence theorem.

## 1. The common metric principal part

Use the Einstein metric g_E=b g_J and write g=g_E throughout this note. Let
phi=(b,c^A), a=sqrt(3/2)M, and r_c=a log b. The selected scalar metric is

\[
 G_{bb}=\frac{3M^2}{2b^2},\qquad G_{AB}=\frac{M_F^2}{b}\delta_{AB}.
 \tag{1}
\]

It is uniformly positive on every compact coordinate patch with b bounded
away from zero. Its negative target curvature is a zeroth-order curvature
term in a linearized wave-map equation, not a negative principal norm. The
Jordan metric has the same null cone because b>0. The use of Einstein variables
here is a classical covariant field redefinition, not a claim of quantum frame
equivalence or an uncorrected canonical transformation including lapse momenta.

Choose a smooth background connection and generalized harmonic constraint
C^mu=g^{alpha beta}(Gamma^mu_alpha beta-hatGamma^mu_alpha beta)-H^mu,
where the prescribed H depends on coordinates and undifferentiated fields,
not their derivatives. Use the reduced equations

\[
 R_{\mu\nu}-\nabla_{(\mu}C_{\nu)}
   =M^{-2}(T_{\mu\nu}-\tfrac12g_{\mu\nu}T),
\]
\[
 \Box_g\phi^I+\Gamma^I{}_{JK}(\phi)D\phi^J\cdot D\phi^K
       -G^{IJ}\partial_J U=\text{the remaining variational matter forces}.
 \tag{2}
\]

The metric principal part is -g^{alpha beta}partial_alpha partial_beta
g_mu nu/2. The scalar principal part is G_IJ Box_g phi^J. Gauge-fixed bulk
Yang--Mills/PQ waves also have this base cone and their positive internal
derivative term. An internal coordinate labels fields of this four-dimensional
action; there is one metric and one lapse. None of these statements imposes the
discarded five-dimensional Einstein equations.

Ordinary bosonic stresses are quadratic in first derivatives of their fields;
they are lower-order sources after first-order wave reduction. The exception
needing further treatment is fermionic stress: it contains an uncontracted first
derivative of a first-order field. Section 7 explains why that changes the
coupled regularity argument.

## 2. An exact invariant sector with nonzero endpoint sources

Work in the product carrier-compatible sector on a closed spin spatial
three-manifold, for example the selected T3 reference. Set all odd fields to
zero. Keep the non-Abelian graph connection flat with fixed generic Wilson
invariant w=w_*, fix the compatible sigma reference with D_mu Sigma=0, and set
the relative PQ connection B=0. Retain arbitrary real

\[
 Q(x,r)=v(x,r)/\sqrt2,\qquad 0\leq r\leq1,
 \tag{3}
\]

together with the dynamical g,b,c. The source constants J0,JL are the actual
fixed real aligned sources, and m,L0>0. No instantaneous minimizing profile is
substituted for v.

This is invariant under the equations of the selected action. A real messenger
has identically zero PQ current, including for spatially varying v; real
sources preserve its real equation. Flat colour curvature kills the mixed
topological current. At w=w_* both the Wilson matching force and its b force
vanish. Vanishing fermions remove the c-dependent graph currents, while the
sigma and Yang--Mills currents vanish in the fixed flat reference. The omitted
fields therefore satisfy their equations, rather than being discarded despite
nonzero sources. This assertion uses the selected absence of extra portals or
nonminimal terms at leading order; arbitrary new EFT terms need not preserve
this sector.

Let U_0(b,c) be the selected Jordan potential divided by b^2 with the Wilson
term evaluated at its minimum. It includes V_ct,Q/b^2 and the supplied radius
barrier. It does not include the on-shell E_Q, since v is retained. The exact
Einstein-frame action in this sector is

\[
 S=\int_X\sqrt{-g}\left[\frac{M^2}{2}R
 -\frac12G_{IJ}\partial\phi^I\cdot\partial\phi^J-U_0
 -\frac{L_0}{2}\int_0^1\partial v\cdot\partial v\,dr
 -\mathcal V_Q(b,v)\right],
 \tag{4}
\]
\[
 \mathcal V_Q=
 \frac{1}{2L_0b^3}\int_0^1v_r^2dr
 +\frac{m^2L_0}{2b}\int_0^1v^2dr
 -\frac{\sqrt2}{b^2}(J_0v_0+J_Lv_1).
 \tag{5}
\]

The constant L0 in the base kinetic term follows from ell_l/b=L0. Thus there
is no hidden b-dependent messenger base kinetic metric in these raw Einstein
coordinates. Variation gives

\[
 \Box_gv+c_r(b)v_{rr}-\frac{m^2}{b}v=0,
 \qquad c_r(b)=\frac1{L_0^2b^3}>0,
 \qquad \epsilon v_r=\sqrt2L_0bJ_v\quad(r=0,1),
 \tag{6}
\]

where epsilon=-1,+1 respectively. The scalar equation in (2) now has total
potential U_0+V_Q. In particular the partial b derivative, holding v fixed, is

\[
 \partial_b\mathcal V_Q=
 -\frac{3}{2L_0b^4}\|v_r\|_2^2
 -\frac{m^2L_0}{2b^2}\|v\|_2^2
 +\frac{2\sqrt2}{b^3}(J_0v_0+J_Lv_1).
 \tag{7}
\]

This is the dynamical force. Replacing it by the derivative of a static source
energy would change the evolution problem. The same action gives

\[
 T^Q_{\mu\nu}=L_0\int_0^1
  (\partial_\mu v\partial_\nu v
    -\tfrac12g_{\mu\nu}\partial v\cdot\partial v)dr
          -g_{\mu\nu}\mathcal V_Q.
 \tag{8}
\]

There is no second base derivative of any matter field in (7) or (8).

## 3. Fixed boundary flux and a positive first-order energy

Choose a fixed smooth polynomial a(r) with
a'(0)=-J0 and a'(1)=JL; for instance
a=-J0 r+(J0+JL)r^2/2. Put A(r)=sqrt2 L0 a(r) and introduce

\[
 w=v_r-bA'(r),\qquad w|_{r=0,1}=0.
 \tag{9}
\]

This is an exact change of flux variables. In particular it is not a truncation
of v or a field-dependent endpoint-only whitening. In an ADM chart set
D_t=partial_t-beta^a partial_a, u=N^{-1}D_tv and p_a=partial_a v. The
first-order equations have principal terms

\[
 D_tv=Nu,\qquad
 D_tp_a=N\partial_a u+\text{zeroth-order terms},
\]
\[
 D_tu=N\gamma^{ab}\partial_a p_b+Nc_r\partial_rw
                         +\text{zeroth-order terms},
\]
\[
 D_tw=N\partial_ru-A'D_tb.
 \tag{10}
\]

Here zeroth order is in the complete first-order unknowns, including the
metric/scalar first derivatives. For example c_r b A''-m^2v/b occurs in the u
equation. The identity for w uses that N,beta and b are independent of r.

The messenger symmetrizer and a convenient coercive energy are

\[
 e_Q=\frac{L_0}{2}
      (u^2+\gamma^{ab}p_ap_b+c_rw^2+v^2).
 \tag{11}
\]

The last v^2 is an energy-estimate term, not an added action or physical mass.
The internal flux is N L0 c_r u w, which is zero at both endpoints. In the
normal (u,w) block the boundary matrix has one positive and one negative
eigenvalue; w=0 is a maximal zero-flux subspace. The remaining components have
zero normal speed. Hence the boundary has constant characteristic multiplicity
on the positive-b patch. It imposes no extra Dirichlet condition on u.

All r-dependent added coefficients A',A'' are fixed smooth functions. The term
-A'D_tb in (10) is bounded by the scalar first-order energy. The source traces
in (7),(8) also cause no derivative loss: on the unit interval,

\[
 |v_0|+|v_1|\leq2\|v\|_{L^2_r}+2\|v_r\|_{L^2_r}
 \leq2\|v\|_2+2\|w\|_2+2|b|\|A'\|_2.
 \tag{12}
\]

The first inequality follows by averaging the fundamental theorem of calculus;
the constants are deliberately generous. The same bound applies after any
base derivative, with partial^alpha b in the last term. Consequently, for
integer k>3/2, Hilbert-valued Sobolev multiplication on the three-dimensional
base gives, on a bounded positive field patch,

\[
 \|\partial_b\mathcal V_Q\|_{H_x^k}
 +\|T^Q\|_{H_x^k}
 \leq C_k(\|g,b\|_{H_x^{k+1}},b_-^{-1})
       [1+\|v,u,p,w\|_{H_x^kL_r^2}^{2}].
 \tag{13}
\]

For (13), the identity v_r=w+bA' is used rather than treating an unconstrained
L2 field as having a trace. The estimate is locally Lipschitz, with one factor
replaced by a difference. Integration in r is a bounded bilinear pairing:
no positive power of a mode cutoff appears.

The alternative lift v=eta+bA makes eta_r=0. It pulls the positive kinetic
metric back to G_IJ dphi^I dphi^J+L0||deta+A db||^2. Its mixed kinetic entries
are therefore positive in the full block, not an extra negative radion term.
Expansion of (5) and integration of its cross term cancel every eta endpoint
source: [A'eta]_0^1=sqrt2 L0(J0 eta0+JL eta1). The remaining eta potential has
homogeneous Neumann variation and only smooth L2 linear forcing. This is an
independent boundary-domain check on (9)--(12).

## 4. Local evolution theorem for this continuum sector

**Theorem (smooth/high-regularity invariant sector).** Fix s,L0,M,M_F,m and
the sources as in the action, a closed smooth spatial three-manifold, and a
compact scalar coordinate patch with b>=b_->0. Take smooth initial data for
g,phi,v and their normal time derivatives, with a spacelike initial slice,
positive lapse, and the gravitational Hamiltonian and momentum constraints.
Choose harmonic initial gauge data. Require the natural condition (6) and its
successive time compatibility conditions at the two interval endpoints.
The initial first-order variables satisfy p_a=partial_a v and w=v_r-bA'
exactly; they are not freely assigned extra initial coordinates.
There is a nonzero time slab on which these data have a unique smooth solution
of the selected coupled equations within the invariant sector, in the chosen
harmonic gauge. The interval is retained without Galerkin truncation. The
solution preserves the constraints and depends continuously on compatible
data. The positivity patch persists after shortening the slab if necessary.

A sufficient, deliberately nonoptimal finite regularity formulation uses
integer k>=6: g,phi in H^{k+1}(Sigma), their velocities in H^k; v in
H^{k+1}(Sigma times I), its velocity in H^k; and the equation-generated endpoint
time jets of w through order k vanish wherever the corresponding traces are
defined. The solution has the corresponding first-order H^k regularity and
one time derivative in H^{k-1}. Smooth data satisfy every finite version.
Lifespan is controlled by a bounded high norm, the positive metric/lapse and b
margins, and the fixed smooth coefficients. This is not an optimal low Sobolev
regularity result or a global continuation assertion.

Here are the ingredients proving the assertion, including the boundary and
mixed-dimensional points that an appeal to a scalar wave theorem would omit.

1. Reduce the ten harmonic metric equations and the 313 target wave equations
to first order on Sigma. Their principal symmetrizers are the ordinary positive
wave energy and G. Couple them to (10). The base principal symbol is block
diagonal; the r principal symbol is just the positive (u,w) pair. Sources
(7),(8) are locally Lipschitz maps of the first-order state by (12),(13).
There are no nonlocal derivatives in x. The r integrals are bounded pairings,
so the system is a finite base system coupled to a Hilbert-valued interval
system with the same energy estimates, rather than fictitious additional
Einstein equations at every r.

2. For a linear iterate with smooth frozen coefficients, integrate the
symmetrized energy on Sigma and Sigma times I. The base has no boundary and
the internal endpoint contribution is zero by (9). Coefficient derivatives,
the b-velocity forcing in (10), and all lower terms are bounded by the combined
energy. Existence for this linear reflecting problem follows by tangential
regularization and the one-dimensional maximal zero-flux (u,w) realization;
the energy bound passes to the limit. Equivalently, the homogeneous-Neumann
lift gives the closed positive wave form. This uses the full interval
realization, not a sampled determinant or formal mode solution.

3. Commute time and base-tangential derivatives through order k. They preserve
w=0 exactly. No normal derivative is commuted across the boundary condition.
The normal derivatives needed in coefficient commutators are recovered from

\[
 \partial_ru=N^{-1}(D_tw+A'D_tb),\qquad
 \partial_rw=(Nc_r)^{-1}
      (D_tu-N\gamma^{ab}\partial_ap_b-\text{lower terms}),
 \]
\[
 \partial_rv=w+bA',\qquad
 \partial_rp_a=\partial_a(w+bA').
 \tag{14}
\]

Thus a single normal derivative of a lower differentiated state costs one
time or base derivative of that state, not an additional derivative beyond
the energy order. Iterating (14) recovers all normal derivatives up to that
order. Uniform invertibility of N and c_r is essential. The r-independent
metric and scalar coefficients and smooth A ensure this recovery has no
uncontrolled normal derivative of a coefficient. The initial time derivatives
are computed from the equations; their zero boundary jets are exactly the
stated compatibility conditions. In particular this is not the incorrect
claim that generic characteristic systems recover every normal derivative.

4. Sobolev product/commutator estimates, (13) and (14) now bound the sum E_k of
the time/tangential first-order energies and its recovered normal norms. On a
bounded iterate ball one has

\[
 E_k(t)\leq C E_k(0)+C\int_0^t[1+E_k(\tau)]d\tau.
 \tag{15}
\]

The constants depend on that ball and the positivity margins, not on a
regularization parameter. The same calculation for two iterates one order
lower gives a contraction on a sufficiently short slab. One can freeze b in
the nonhomogeneous flux, solve the v equation, and define each iterate's w
using that same frozen b. This retains (12) at the iteration stage; it does
not assign traces to unconstrained ambient fields. The coefficient iterates
are chosen with the common equation-generated initial time jets through the
required compatibility order, starting with a smooth extension of those jets.
Thus the frozen boundary data have the same compatible initial jets; freezing
an arbitrary unrelated b path would not suffice. The resulting uniform
high estimate, lower-norm convergence and standard smoothing argument give
existence, uniqueness and continuous dependence. Compatible smooth data
bootstrap by (14). This is the usual symmetric-hyperbolic energy construction
with the additional bounded r pairings and source-flux transformation shown
explicitly here.

The constant-rank boundary framework is treated by
[Secchi, *Well-posedness of characteristic symmetric hyperbolic systems*](https://doi.org/10.1007/BF00379552).
The present special recovery equations and pairings are the reason that a
generic characteristic-boundary regularity assertion is not being imported
unchecked. This theorem does not cover a shrinking edge or a singular b patch.

## 5. Constraint propagation, including internal source flux

The source terms in (5) are necessary for stress conservation. Let
\(
 \mathcal B_v=\epsilon v_r/(L_0b^3)-\sqrt2J_v/b^2
\).
Direct differentiation of (8), integration by parts in r and the scalar
equations give a Noether identity of the form

\[
 \nabla^\mu T_{\mu\nu}
   =\mathcal E_I\partial_\nu\phi^I
     +L_0\int_0^1\mathcal E_v\partial_\nu v\,dr
     -\sum_{v=0,1}\mathcal B_v\partial_\nu v_v.
 \tag{16}
\]

Here E_I are the covariant scalar Euler equations with their target metric,
and E_v is the left side of (6). The last term vanishes by the natural source
condition. Omitting the endpoint source stress while retaining its Robin
condition would invalidate this identity. No second base derivative source
has been discarded.

Taking the divergence of the reduced Einstein equation yields

\[
 \Box_g C_\nu+R_{\nu\mu}C^\mu=0.
 \tag{17}
\]

Initial C=0 together with the Hamiltonian/momentum constraints gives its zero
normal derivative. Uniqueness for (17) implies C=0, so the reduced solution
solves the unreduced four-dimensional equations. The first-order defining
constraints p_a=partial_a v and w=v_r-bA' propagate directly from (10), as do
the usual metric/scalar wave-reduction constraints. There is no independent
gravitational boundary condition at the ends of the internal interval.

The gauge and phase equations of the omitted fields vanish identically in
this invariant sector, so their Gauss constraints remain zero. In the general
system their propagation instead requires the full sigma/fermion boundary
Ward identity and the actual conormal conditions; it cannot be inferred from
(17) alone. The gauge-invariant mixed topological term is metric independent
in the selected independent-connection presentation, but its gauge canonical
momentum shift must be retained outside this flat-colour sector.

## 6. A useful exact reduction of fermion coefficient forces

Return to the complete physical source carrier in a fixed geometric source
chart. Suppress the physical neutral half weight, which multiplies every term
uniformly when that redundant Real presentation is used. Set
E=y+Bx, K_A=partial_A K, and use the boundary equation

\[
 iKs^\mu D_\mu x+\frac i2(D_\mu K)s^\mu x=E.
 \tag{18}
\]

For a parallel source Weyl structure the supported K,K_A and D_mu K commute
with s^mu. Inserting (18) and its adjoint into the exact variational force gives

\[
 \begin{split}
 \mathcal J_A={}&\frac i2
   [x^\dagger K_As^\mu D_\mu x
       -(D_\mu x)^\dagger s^\mu K_Ax]-x^\dagger B_Ax\\
 ={}&\operatorname{Re}[x^\dagger K_AK^{-1}(y+Bx)]-x^\dagger B_Ax\\
 &+\frac i4x^\dagger s^\mu
  [(D_\mu K)K^{-1}K_A-K_AK^{-1}(D_\mu K)]x.
 \end{split}
 \tag{19}
\]

No fermion tangential derivative remains. This is an on-shell-equivalent
coupled scalar equation, not an off-shell change of action. It retains the
noncommuting connection term; setting it to zero would change the dynamics.
For ordinary complex coefficients Re z means (z+z^dagger)/2. For Grassmann
fields the first term denotes that same ordered Hermitian half-sum, with the
adjoint reversing odd products; it does not commute the odd factors. The
matrix identity can also be checked on independent coefficient components
before assembling their ordered Grassmann monomials.
The same algebra works for a sigma variation delta K in place of K_A. If
source maps genuinely move, the previously derived polarization and induced
connection terms must accompany it. They cannot be frozen while using (19).

The right side needs x and its complement y as actual bulk traces. Uniform K
positivity alone gives neither trace. An augmented spatial graph estimate must
control both, with the complete conjugate/Real carrier. If psi has the graph
regularity H_x^k H_r^1 and endpoint coordinates have their tangential Sobolev
norm, (19) has the corresponding tame base product estimate. The weaker
isotropic first-order domain yields complementary traces at its actual trace
regularity and must not silently be promoted to H_x^k H_r^1.

In local canonical coordinates chi=K^(1/2)x, the same surviving effect is the
anti-Hermitian coefficient connection Omega_I and its curvature. Its time
current shifts p_I by J_I=i chi^dagger Omega_I chi. With the reduced graded
bracket {chi,chi^dagger}=-i, the mechanical momentum Pi=p-J has
{Pi_I,Pi_J}=i chi^dagger F_IJ chi. Neither positivity of G nor equation (19)
permits setting those brackets to zero. A complete transformation of the graph
domain is required to use canonical coordinates globally; endpoint-only
whitening is not a proof of that transformation.

## 7. What still obstructs a generic commuting-spinor theorem

The metric force includes the symmetrized Hilbert stress
bar psi Gamma_(mu D_nu)psi and its adjoint, with the graph integral and boundary
K-weighted stress. Unlike (19), it has an uncontracted tangential derivative.
The radius force also contains the internal stress with a normal derivative.
The natural estimate has the schematic form

\[
 \|T_F\|_{H_x^{k-1}}
 \lesssim C(\text{bosonic coefficients})
 (\|\psi\|_{H_x^kL_r^2}+\|\partial_r\psi\|_{H_x^{k-1}L_r^2}
      +\|x\|_{H_x^k})^2,
 \tag{20}
\]

with enough additional trace regularity for every complementary boundary
term. Coefficients and their derivatives are included in C. This is a required
tame estimate in a definite domain, not a conclusion from an L2 propagator.

For ordinary commuting spinor coefficients, first-order reduction of the
metric wave equation therefore has a derivative of the Dirac field on its
right side. The converse Dirac equation contains the spin connection, hence
first metric derivatives. Its algebraic local-Lorentz gauge reduction and
field-dependent source connection have to be included together. The resulting
mixed principal matrix cannot be certified strongly hyperbolic by merely
listing the separate wave and Dirac characteristics. As a negative control,

\[
 (\partial_t-\partial_x)u=\partial_x\psi,\qquad
 (\partial_t-\partial_x)\psi=0
 \tag{21}
\]

has the same real speed in both blocks but a Fourier solution with growth
t|xi| from the off-diagonal entry. This refutes that proposed proof method;
it is not a claim that the actual Einstein--Dirac system has this defect.

Ordinary Einstein--Dirac theory has special Clifford, differential and gauge
structure that can be used in hyperbolic reductions. A proper metric-dependent
spinor identification is treated in
[Muller and Nowaczyk, *A Universal Spinor Bundle and the Einstein--Dirac--Maxwell Equation as a Variational Theory*](https://arxiv.org/abs/1504.01034).
Its boundary-free result does not supply the present Wentzell/source-supported
graph domain. Here one must either exhibit an appropriate prolonged symmetric
system and its compatible boundary conditions, or prove a coupled tame energy
estimate which controls (20) without derivative loss. Differentiating the
Dirac equation introduces curvature and differentiated endpoint conditions;
declaring a derivative spinor to be a fresh copy of the original domain is
incorrect. Tetrad/local-Lorentz constraints and the true graded boundary
symplectic form must survive this construction. This remains a specific
analytic obligation of the full model.

## 8. Finite Grassmann coefficients give a different, triangular problem

There is a precise alternative classical interpretation, distinct from using
commuting spinors or quantum expectation values. Fix a finite real Grassmann
algebra Lambda_N, with compatible complex conjugation on its complexification.
Take bosonic fields even and fermions odd. Smooth coefficient functions such
as b^-1, exp H and the target connection are evaluated by the finite Taylor
expansion about their ordinary body. Invertibility and the causal cone are
decided by that body. No order relation is imposed on nilpotent energies.

Write Z=Z0+Z2+Z4+... for all even fields and Psi=Psi1+Psi3+... . At each degree
the exact classical equations have the triangular structure

\[
 D_F[Z_0]\Psi_{2j+1}=f_{2j+1}(\text{lower degrees}),
 \qquad
 DE_B[Z_0]Z_{2j}=g_{2j}(\text{lower degrees}).
 \tag{22}
\]

The boundary and gauge-fixing equations expand in the same manner. A bilinear
odd source at even degree 2j involves odd degrees at most 2j-1. A correction to
the odd operator at degree 2j+1 multiplies a previously solved odd degree.
Hence the unknown at each stage enters a linear operator on the same body;
there is no nonlinear highest-degree principal symbol to diagonalize.

This proves the following conditional lifting statement: if the chosen smooth
bosonic body is a solution and both full linearized bosonic and fermionic
inhomogeneous boundary problems on it are uniquely solvable for compatible
smooth sources on a time slab, every finite-Grassmann initial datum satisfying
the full constraint and boundary compatibility hierarchy lifts uniquely by
finite induction on that slab. The proof is actual substitution and successive
linear solves, with finitely many coefficient equations. It requires the
inhomogeneous domain/trace lifts, not only homogeneous self-adjoint operators.
The theorem in section 4 proves a nontrivial class of bosonic bodies, but does
not by itself prove all the full gauge/fermion linear problems on those bodies.

At the stationary reference many full linear blocks are already tractable.
Even there, arbitrary degree-one fermion data are not automatically admissible:
on compact T3, unbroken Gauss constraints impose integrated charge conditions,
and the linearized Einstein constraint has a nontrivial cokernel associated
with the stationary symmetries. Degree-two sources must satisfy those range
conditions before a degree-two initial gravitational correction exists.
Solving only the evolution equations does not solve this initial constraint
problem. The lifting statement explicitly assumes the complete initial
constraint hierarchy rather than pretending to have solved these obstructions.

The body's fermionic source is zero in this interpretation. Nilpotent
backreaction is not a real expectation-value stress tensor and is not a
semiclassical gravity prediction. Likewise a classical local-Lorentz/Dirac
bracket construction is not a quantum master equation or an anomaly proof.

## 9. Result and remaining boundary

The selected action now has a genuine nonlinear, constraint-preserving local
evolution sector with spatially varying gravity and all b,c fields, nonzero
endpoint sources and an untruncated real messenger. Its source trace and
normal derivative estimates are explicit. The general coefficient/sigma
fermion derivative force has also been reduced exactly to traces and the
noncommuting kinetic connection by (19).

What remains for unrestricted classical evolution is the full coupled
gauge/sigma/fermion boundary estimate, including metric-dependent spinor
identification, differentiated trace domains, the actual canonical constraints
and compatible initial data. The finite Grassmann hierarchy is a precise
conditional route around a generic commuting-spinor principal-symbol claim;
it cannot bypass unsolved linear boundary problems or compact constraint
range conditions. Higher-curvature EFT terms have not been promoted to an
exact fourth-order evolution theory, and no five-dimensional consistent
truncation, regulator, quantum phase or physical mass prediction is inferred.
