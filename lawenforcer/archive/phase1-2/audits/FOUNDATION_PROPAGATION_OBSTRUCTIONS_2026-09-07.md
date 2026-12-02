# Physical Cartan propagation and exact removal of an unused reduction

7 September 2026. Independent adversarial successor to
[foundation step 1](FOUNDATION_CONFIGURATION_2026-09-07.md) and
[the gauge audit](FOUNDATION_CONFIGURATION_GAUGE_AUDIT_2026-09-07.md).
Only this note is added. No complete action, viable aether theory, quantum
gravity construction, new particle spectrum or modified Card is claimed.

**Result.** Positive Cartan norms do not establish observer independence or
healthy coupled gravity. An explicit positive-target example acquires a
negative tensor kinetic term. Conversely, in the deliberately R-independent
intrinsic graph model, the operator/domain and quantum line can be pulled
back exactly from the theory without R. There is then no additional
determinant or phase obstruction along R. This last statement is a descent
theorem with explicit premises; it neither constructs the underlying
quantum theory nor cancels its remaining gauge, gravitational or boundary
anomalies.

## 1. Positivity is not independence: a measurable elementary example

In a real signature-(1,1) space set eta=diag(1,-1), J_0=eta and let U_t be
a Lorentz boost. The Cartan fundamental symmetry J_t=U_t J_0 U_t^{-1}
gives the positive matrix

\[
 H_t=\eta J_t=
 \begin{pmatrix}\cosh 2t&-\sinh 2t\\-\sinh 2t&\cosh 2t\end{pmatrix}.
\tag{1}
\]

Take a real two-component oscillator with fixed potential,

\[
 L_t=\tfrac12\dot\phi^T H_t\dot\phi
       -\tfrac12m^2\phi^T\phi.
\tag{2}
\]

Every kinetic matrix is positive. Nevertheless the physical squared
frequencies are the eigenvalues of m^2 H_t^{-1}, namely m^2 exp(2t) and
m^2 exp(-2t). A change of variables can normalize the kinetic term, but
then changes the potential by precisely the compensating amount; it does
not identify the two spectra with their t=0 values. All terms would have
to transform together under an actual symmetry to make the dependence
unobservable. Thus an unfamiliar positive metric G_R on field variations
does not itself give an auxiliary observer.

The same warning applies to propagation on metric-fibre coordinates.
Replacing the indefinite DeWitt principal symbol by a positive symbol
selected through R is a change of operator. Smooth density changes or
confining zeroth-order terms do not turn the original indefinite symbol
into a nonnegative elliptic square. The compactly supported high-frequency
counterexample and null-symbol obstruction were already proved in
[SPINOR_COUPLED_VACUUM](SPINOR_COUPLED_VACUUM_2026-09-07.md), section 1.

Even an unchanged retained kernel does not fix the heavy physics. For the
nine-coordinate Bott oscillator with width tau>0, flat-measure conjugation
gives

\[
 B_\tau^2=-\Delta+\tau^2|z|^2-9\tau+2\tau N,
 \qquad \operatorname{Spec} B_\tau^2=\{2\tau k:k\ge0\}.
\tag{3}
\]

Its kernel has dimension one for every tau, while its ordinary heat trace
is coth(t tau)^9 and its heavy thresholds vary. If tau or the localization
centre varies on spacetime, the moving normalized Gaussian also has the
nonzero complement norm

\[
 \langle \partial_\mu u,(1-|u\rangle\langle u|)\partial^\mu u\rangle
 =\tfrac\tau2|\partial a|^2+
   \tfrac9{8\tau^2}(\partial\tau)^2.
\tag{4}
\]

This is a contribution of the base kinetic form, not the complete moving
Dirac square. Its existence already prevents identifying a variable
localization with a harmless change of normalization while omitting the
horizontal connection and heavy mixing. The optional Bott module remains
outside the selected minimal graph branch.

## 2. A definite full-Cartan sigma term, with its sign fixed

For this section only, construct a possible physical-R extension. At fixed
g let V=Sym^2 T^*X with the selected signature-(6,4) DeWitt form G. Use R
for a G-self-adjoint fundamental symmetry, R^2=1, such that G_R(v,w)=G(v,Rw)
is positive. Work in the connected compact-reduction component. The
induced Levi-Civita connection nabla^V preserves G.

A positive invariant target metric on Cartan variations is

\[
 h_R(U,V)=-\tfrac18\operatorname{Tr}_{V}(UV).
\tag{5}
\]

The sign in (5) is essential. In a G-orthonormal basis where
R=diag(I_6,-I_4), a tangent vector is

\[
 \delta R=\begin{pmatrix}0&B\\-B^T&0\end{pmatrix},\qquad
 \operatorname{Tr}(\delta R)^2=-2\operatorname{tr}(BB^T),
\tag{6}
\]

so h_R(delta R,delta R)=tr(BB^T)/4>0 for a nonzero variation. Since
nabla G=0, differentiating R^2=1 and G-self-adjointness shows that
nabla_mu R is such a tangent vector. A possible Lorentzian action is

\[
 S_R=-\frac{f_R^2}{2}\int\sqrt{-g}\,g^{\mu\nu}
                 h_R(\nabla^V_\mu R,\nabla^V_\nu R).
\tag{7}
\]

At fixed background g and positive f_R^2 this has the usual positive
time-derivative sigma kinetic form. Taking the opposite sign in (5) or
(7) would create ordinary scalar ghosts already on that background.
Equation (7) is one supplied kinetic term on the 24-dimensional Cartan
target; the metric-bundle kinematics does not select its coefficient,
potential, other permitted derivative terms or matter couplings.

Crucially, nabla^V contains the spacetime Levi-Civita connection. When g
is dynamical, (7) mixes derivatives of R and g. Fixed-metric positivity
does not test the constrained graviton-plus-R kinetic form.

## 3. Observer restriction and an exact gravity-ghost counterexample

Now restrict to the three-dimensional observer subfamily R=R_n from
foundation step 1, with g(n,n)=-1. This is a restriction of the preceding
extension, not a parametrization of all 24 Cartan coordinates. In the
normalization (5), its induced target metric is exactly

\[
 h_{R_n}(\delta R_n,\delta R_n)=6g(\delta n,\delta n),
 \qquad g(n,\delta n)=0.
\tag{8}
\]

Here is a direct derivation. At g=diag(-1,1,1,1), n=e_0 and
r_n=diag(-1,1,1,1), a variation delta n=v is spatial and

\[
 \delta r_n=\begin{pmatrix}0&2v^T\\-2v&0\end{pmatrix},\qquad
 \delta R_n(h)=(\delta r_n)^T h r_n+r_n^T h\delta r_n.
\tag{9}
\]

The trace-reversal term of R_n is independent of n at fixed g and drops
out of this variation. For v along one spatial axis, r_n delta r_n has
eigenvalues 2|v|,-2|v|,0,0. Its induced infinitesimal Sym^2 action has
weights 4|v|,-4|v|, two copies each of 2|v| and -2|v|, and four zeros.
Because the derivative of an involution anticommutes with it,
Tr_V[(delta R_n)^2]=-48|v|^2. Polarization and covariance give (8).
An independent exact rational computation in the ten symmetric-matrix
basis gives the full three-by-three pullback matrix 6 I_3, including all
off-diagonal zeros (9/9 entries). No spectral fit enters this identity.

Since nabla g=0, equation (8) also applies to spacetime derivatives:

\[
 h_{R_n}(\nabla_\mu R_n,\nabla_\nu R_n)
       =6g(\nabla_\mu n,\nabla_\nu n).
\tag{10}
\]

Consequently (7), together with an Einstein term, gives the explicit
unit-vector action

\[
 S=\frac{M^2}{2}\int\sqrt{-g}\,
 [\mathcal R(g)-c_1\nabla_\mu n_\nu\nabla^\mu n^\nu
                  +\lambda(n^2+1)],\qquad
 c_1=\frac{6f_R^2}{M^2}.
\tag{11}
\]

Lambda enforces the unit constraint; its normalization is conventional.
This is the c1-only Einstein-aether example. General covariance permits
additional two-derivative terms, conventionally written

\[
 -c_2(\nabla\cdot n)^2-c_3\nabla_\mu n_\nu\nabla^\nu n^\mu
 +c_4(n^\mu\nabla_\mu n_\rho)(n^\nu\nabla_\nu n^\rho).
\tag{12}
\]

For fixed Minkowski metric, write n=(sqrt(1+|v|^2),v). The quadratic
vector Lagrangian for (11)-(12) is

\[
 \frac{M^2}{2}\{(c_1+c_4)|\dot v|^2
 -c_1(\partial_i v_j)^2-c_2(\partial_i v_i)^2
 -c_3\partial_i v_j\partial_j v_i\}.
\tag{13}
\]

Thus c1+c4>0, c1>0 and c1+c2+c3>0 are the elementary nondegenerate
time/transverse-gradient/longitudinal-gradient conditions in this
fixed-metric test. They are not the full coupled-gravity conditions.

Indeed take a transverse traceless perturbation h_ij of Minkowski space,
with n=e_0 and no linear vector perturbation in this tensor sector.
Then nabla_i n_j=dot h_ij/2 at linear order. The Einstein and aether terms
give

\[
 L_{TT}^{(2)}=\frac{M^2}{8}
 [(1-c_1-c_3)\dot h_{ij}^2-(\partial_k h_{ij})^2].
\tag{14}
\]

For the positive Cartan action (11), c3=0. Choosing
f_R^2>M^2/6 therefore gives c1>1 and a negative tensor kinetic coefficient,
although the target (5) and the fixed-metric observer kinetic term are
positive. At c1=1 the tensor time-derivative term degenerates, so it cannot
be treated as an ordinary healthy endpoint by this quadratic test.
This is a concrete obstruction to an automatic positivity claim.

The same tensor equation gives

\[
 c_T^2=\frac{1}{1-c_1-c_3}.
\tag{14a}
\]

Consequently even 0<c1<1 with c3=0 has a tensor light cone different
from that of matter minimally coupled to g. Requiring a common metric
light cone in this two-derivative tensor sector therefore requires
c1+c3=0. This is a necessary matching condition, not an observational
bound or a proof of health of the other modes.

It is not a no-go for all physical-R theories. Smaller couplings can avoid
this particular tensor obstruction; the remaining scalar/vector constraint
analysis, matter light cones and interactions still have to be checked.
The independent Einstein-aether wave calculation and the dependence of
the mode speeds on all four coefficients are reviewed by
[Jacobson](https://arxiv.org/abs/0801.1547). Equations (8)-(14) above give
the normalization and counterexample directly for the present R_n map.

If n is additionally constrained to a normalized gradient of a time field,
nabla n contains second derivatives of that field. Such a foliation model
needs its own degeneracy and constraint analysis; the appearance of
higher derivatives is not by itself a proof of an Ostrogradsky mode.
An arbitrary observer n is not automatically hypersurface orthogonal.

## 4. What exact forgetting of R actually requires

Return to the selected minimal intrinsic graph branch; the actions
(7)-(12) are **not** inserted into it. Let C_0 contain g, the actual graph
bundles, all sigma and coefficient fields, b, the chosen relative PQ data,
fermions and fixed model data. Impose the metric-carrier class restriction.
Let C_R additionally carry a compact reduction R, and let p forget R.

For fixed g the compatible reductions lie in the associated symmetric
space SO_0(6,4)/(SO(6) x SO(4)). In the chosen component their section space
is nonempty and contractible. A concrete proof uses one reference splitting
V=V_+ plus V_-: every positive six-plane is the graph of a linear map
T:V_+->V_- with operator norm less than one. These form a convex matrix
ball. Pointwise T->tT contracts the smooth section space to the reference
reduction. The reference is needed for this proof, not as physical data.
Induced reductions along a homotopy have isomorphic principal carriers.
In the globally hyperbolic category the explicit carrier criterion is also
R-independent: rho_2 c1(det F)=0.

This argument concerns ordinary compact reductions of the fixed underlying
spin structure. If additional framings, chosen cover lifts, polarization
sectors, restrictions at infinity or boundary values are allowed to vary
independently, they can supply further components or data. They are not
silently removed with R. In particular, do not vary a discrete spin lift
while invoking the contraction of a continuous Cartan target.

Contractibility alone does **not** make R auxiliary. Exact elimination is
justified in the selected model by the following stronger premises:

1. The classical action and all source couplings factor as S_R=p^*S_0.
   No G_R kinetic term, R-dependent localization, observer-selected boundary
   coefficient or physical soldering remains.
2. The Hilbert or causal field spaces, differential operators, augmented
   graph domains, real structures and boundary trivializations are
   constructed intrinsically from C_0. At fixed C_0 these are literally
   the same data for every R, or are related by a specified coherent
   identification pulled back from C_0.
3. Whenever a regulator, measure, state or determinant-line connection is
   used, it too is chosen on C_0 and pulled back. Counterterms and finite
   phase normalizations are chosen there, not independently for each R.
4. The physical configuration category either omits R or explicitly adds
   the unique auxiliary arrow between any two R values over the same C_0.
   This is a new declared auxiliary equivalence, not an element of the
   compact internal gauge group and not an independence theorem for (7).

Without the fourth step, an unconstrained integral over an action-free R
contains a redundant volume. Its value is not automatically one. Omitting
R is the cleanest definition. With all four premises, p is the identity on
physical graph data, so every correlator, operator and admissible state
assignment defined on C_0 has an exactly R-independent pullback.

This is stronger than an approximate decoupling claim. It requires no
large mass for R and predicts no R particles. It is also more modest than
deriving the graph: the intrinsic graph action and its propagation remain
supplied or to be completed on C_0.

## 5. Determinants, phases and boundary data under this projection

Suppose a determinant/Pfaffian construction exists for the chosen graph
family over some domain of C_0. Let its line and connection be
(L_0,nabla_0). Under the preceding premises,

\[
 (L_R,\nabla_R)=p^*(L_0,\nabla_0).
\tag{15}
\]

For a vertical tangent delta R, the pulled-back connection has no vertical
component in the canonical pullback identification. Its parallel transport
between two R values over the same C_0 is the identity, its vertical and
mixed curvature components vanish, and every closed vertical loop has
holonomy one. A chosen normalized section on C_0 pulls back with the same
phase. The statement also holds when the determinant section vanishes:
the line remains defined, even though a scalar logarithm does not exist
at a zero. It does not assert that L_0 has an anomaly-free global
trivialization or a nowhere-vanishing determinant.

The proof of (15) uses identity of the complete intrinsic family, including
the domain and regulator. Equal spectra or contractibility of the R space
alone would be insufficient. For example, rank-one eigenspaces of
H(x,y)=U(x,y) sigma_3 U(x,y)^-1 with
U=exp(i x sigma_1/2) exp(i y sigma_2/2) have constant eigenvalues but
nonzero Berry curvature near (0,0). A trivial line bundle over a
contractible patch can carry a nonflat connection. Supplying arbitrary
R-dependent eigenspace identifications is therefore weaker than a
pullback from the intrinsic graph.

The present graph boundary kinetic states, charged/conjugate neutral caps,
Majorana maps and source projectors have definitions in the genuine graph
representations. R does not enter them in the minimal model. Holding g
fixed also holds its spacetime spin structure and spin connection fixed;
the vertical Cartan field is not a second spacetime spinor polarization.
Changing a chosen spin lift, Pfaffian orientation, cap convention or
physical phase normalization while changing R would violate premise 2
or 3 and has no automatic cancellation.

Likewise, the PQ line bundle with its two endpoint trivializations, its
connection B, messenger and sources are part of C_0. A relative line can
have class in H^2(X x I,X x boundary I;Z)=H^1(X;Z), producing a winding
circle-valued holonomy. Forgetting R preserves this class and both
trivializations. It neither requires a global real axion angle nor
performs a forbidden endpoint PQ rotation. The QCD-relative phase,
integral mixed topological coupling and source phases are unchanged.

Thus no **new vertical-R** determinant, Pfaffian or relative-PQ obstruction
is present under (15). The previously open full graph anomaly/inflow,
Lorentzian construction, global phase matching and ultraviolet PQ-quality
problems remain exactly those of C_0. The result is compatible with a
nontrivial anomaly line on C_0; pullback does not trivialize that line.

## 6. The auxiliary shift is not cancellation of the graph anomaly

In a local coordinate chart phi^a for the discarded reduction, the new
auxiliary identification can be resolved formally by shift ghosts chi^a:

\[
 s_{aux}\phi^a=\chi^a,\qquad s_{aux}\chi^a=0,
 \qquad s_{aux}C_0=0.
\tag{16}
\]

On local polynomial jets, the homotopy taking each chi jet to the
corresponding phi jet obeys {s_aux,kappa}=N_aux. A closed term with
positive auxiliary degree is exact, by division by that degree. This is
the usual contractible-pair argument; its algebraic formulation is given
in [Barnich, Brandt and Henneaux](https://arxiv.org/abs/hep-th/0002245).
It assumes the relevant local function class, compatible boundary
conditions and no unpaired auxiliary boundary modes.

The argument leaves the BRST cohomology of C_0 intact. In particular,
an anomaly depending only on the true graph gauge/diffeomorphism ghosts
has auxiliary degree zero and is **not** made exact by (16). At the
classical level one may append the elementary antifield term
integral phi^*_a chi^a only after the base master action and the compatible
combined diffeomorphism action have been specified. In coordinates whose
definition depends on g, its transformations must be transported too.
The local shift formula alone is not a global BV construction for gravity.

A regulator and renormalization prescription defined on C_0 and pulled
back preserve the auxiliary identity by construction. Since there are no
R vertices, this does not ask a loop calculation to cancel an R coupling.
Adding an R-dependent finite counterterm would instead change the selected
model or break that identity. This supplies a consistent independence
prescription; it does not show that the original metric-fibre operator,
an R-dependent Bott extension or every allowed completion obeys it.

## 7. Consequence for the next foundation step

The intrinsic graph route can remove an unused R exactly by the declared
projection above. This keeps the carrier-class restriction and independent
graph fields, and resolves the **auxiliary-R** question within that choice.
Its next work is the actual R-independent causal action, variable-radius
domain and constraints, together with their quantum construction.

The physical-R route is a different model. Equations (5)-(14) show how to
write a concrete Cartan/observer kinetic term and expose a real kinetic
failure that positivity of G_R misses. It needs its own coupling bounds,
constraint reduction, matter propagation and metric response. No theorem
in this note identifies these two routes, or supplies observer independence
for a theory that really uses R in its action or principal symbol.
