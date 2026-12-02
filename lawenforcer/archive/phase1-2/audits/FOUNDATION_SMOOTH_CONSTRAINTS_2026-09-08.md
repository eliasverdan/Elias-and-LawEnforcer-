# Smooth constrained approximation and a spatially varying full-action sector

8 September 2026. New successor, with no change to any earlier artifact,
Card, canon or action input. Every assertion concerns the selected leading
two-derivative action \(S_2\), including its integral colour-character
coupling. Curvature-squared and higher-derivative matching terms retain their
perturbative EFT status and are not varied as exact extra equations here.
The spatial topology remains \(\mathbb T^3\).

**Main result.** There is an infinite-dimensional family of ordinary smooth
full-\(S_2\) solutions with spatially varying colour fields and a dynamical
metric. It includes genuinely nonanalytic constrained data, retains the
exact sourced messenger interval, and satisfies all physical graph endpoint
conditions for every time of its existence. The construction embeds a
source-free Einstein–Maxwell field together with its Lorentzian Hodge dual
in two orthogonal colour Cartans already present in the action. It is not
an added Maxwell species or a general non-Abelian boundary theorem.

For this family, smoothing the free conformal data and solving one monotone
elliptic equation gives a compatibility-preserving approximation with a
common smooth lifespan. The final sections identify what can be retained
from this construction in a general constrained approximation, and why a
naive elliptic or spectral projection still does not prove the unrestricted
moving-sigma theorem.

## 1. The dual pair and its metric identities

Let \((X,g)\) be an oriented Lorentzian four-manifold with signature
\((-+++)\), and use the Hodge operator determined by that orientation and
metric. On real two-forms,
\[
 *^2=-1,\qquad
 (*f)_{\mu\nu}(*f)^{\mu\nu}=-f_{\mu\nu}f^{\mu\nu},\qquad
 *f\wedge*f=-f\wedge f .
 \tag{1}
\]
The last identity is Lorentzian; replacing it by its Euclidean sign would
destroy this construction. The component identity
\[
 (*f)_{\mu\rho}(*f)_\nu{}^\rho
       =f_{\mu\rho}f_\nu{}^\rho-\tfrac12g_{\mu\nu}f_{\alpha\beta}f^{\alpha\beta}
 \tag{2}
\]
gives the exact duality invariance of the Maxwell stress,
\[
 T_{\mu\nu}(f)=f_{\mu\rho}f_\nu{}^\rho-\tfrac14g_{\mu\nu}f^2,
 \qquad T_{\mu\nu}(*f)=T_{\mu\nu}(f).
 \tag{3}
\]
These formulas follow from contraction of the oriented volume tensors, or
from the orthonormal electric/magnetic transformation
\((E,B)\mapsto(B,-E)\), with the chosen orientation.

Use Hermitian colour generators
\[
 T_1=\frac1{\sqrt3}\operatorname{diag}(1,1,-2),\qquad
 T_2=\operatorname{diag}(1,-1,0).
 \tag{4}
\]
They commute, are traceless, and satisfy
\[
 \operatorname{Tr}(T_1T_2)=0,\qquad
 \operatorname{Tr}T_1^2=\operatorname{Tr}T_2^2=2.
 \tag{5}
\]
For a source-free Maxwell two-form
\[
 df=0,\qquad d*f=0,
 \tag{6}
\]
define the Hermitian colour curvature
\[
 \mathcal F=T_1 f+T_2*f.
 \tag{7}
\]
The trace orthogonality removes every mixed term. Equations (1)–(5) give
\[
 \operatorname{Tr}\mathcal F=0,\qquad
 \operatorname{Tr}(\mathcal F_{\mu\nu}\mathcal F^{\mu\nu})=0,\qquad
 \operatorname{Tr}(\mathcal F\wedge\mathcal F)=0,
 \tag{8}
\]
but its ordinary gauge stress is
\[
 T_{\mu\nu}^{\rm colour}=4\kappa_c T_{\mu\nu}(f).
 \tag{9}
\]
Here \(\kappa_c>0\) is precisely the sum of the two physical colour kinetic
coefficients at \(b=1\), including the selected embedding indices, in the
normalization of (5). It is the same coefficient defined in section 6 of
[FOUNDATION_NONLINEAR_CONSTRAINTS](FOUNDATION_NONLINEAR_CONSTRAINTS_2026-09-08.md).
In these conventions the full gauge term is
\(-\kappa_cb\,\operatorname{Tr}\mathcal F^2/4\). Each Cartan has trace norm
two and \(T(*f)=T(f)\), which fixes the factor four in (9).

This is an **on-shell embedding of solutions**. It is not obtained by
substituting (7) into an action and then varying \(f,g\). That substitution
makes the displayed kinetic scalar zero because the Hodge operator itself
depends on \(g\), and would falsely erase (9). All equations below are
obtained by varying the original independent colour connections and metric
first, and then evaluating (7).

## 2. Global potentials on the original torus

Take a globally hyperbolic short slab \(X=(-T,T)\times\mathbb T^3\), with
the fixed orientation and spin structure. Impose the zero-period conditions
\[
 [\,i_0^*f\,]=[\,i_0^**f\,]=0
                  \quad\hbox{in }H^2_{\rm dR}(\mathbb T^3).
 \tag{10}
\]
They are respectively magnetic and electric flux conditions, not local
charge equations alone.

Both forms in (6) are closed on spacetime. Their periods on transported
spatial two-cycles are constant by Stokes' theorem. More strongly, the
inclusion of a time slice is a homotopy equivalence of the slab, so (10)
implies
\[
 f=d\alpha,\qquad *f=d\beta
 \tag{11}
\]
for globally defined smooth real one-forms \(\alpha,\beta\) on \(X\).
Potentials can be chosen continuously in the initial data using a fixed
spatial Hodge inverse followed by time integration; harmonic potential
freedoms can be fixed once. Temporal gauge is attainable by a smooth
time-dependent scalar gauge transformation.

The actual anti-Hermitian colour connection is therefore
\[
 A_c=-i(T_1\alpha+T_2\beta),\qquad F_{A_c}=-i\mathcal F.
 \tag{12}
\]
It is a global connection on the existing trivial \(SU(3)\) bundle.
Although \(T_1\) is not an integral cocharacter in that normalization, no
nonzero integral flux is assigned to it: both curvature cohomology classes
are zero. A global Lie-algebra-valued connection one-form requires no
cocharacter quantization of its arbitrary real coefficients. This avoids
silently supplying an irrational nonzero magnetic flux.

Use (12), pulled back independently of the internal coordinate, on the
long colour factor and on its short \(SU(4)\) colour block. The weak
bundle is taken in the original compatible reference component, and the
chosen weak Wilson connection commutes with colour. The two connections
use the diagonal colour identification at the junction. All faithful SM
determinant and carrier classes remain those of the compatible trivial
colour/weak bundle; no new topological category is introduced.

The more general nonzero quantized flux sector of the preceding Bianchi-I
example remains valid, but is not needed for (11). Here the zero-period
sector allows arbitrary smooth spatial dependence.

## 3. Verification of every selected field equation

Let \(g,f\) solve
\[
 M^2G_{\mu\nu}(g)=4\kappa_c T_{\mu\nu}(f),\qquad df=d*f=0.
 \tag{13}
\]
Set the other fields to
\[
 b=1,\quad c=c_*,\quad Q(x,r)=v_*(r)/\sqrt2,\quad B_{\rm PQ}=0,\quad
 \Psi=0,
 \tag{14}
\]
with the exact fixed sourced profile and counterterms of \(S_2\). Keep the
covariantly constant reference junction sigma and the chosen weak Wilson
invariant \(w_*\). The following checks use the full independent variations.

1. **Both bulk gauge equations.** All Cartan commutators vanish. By (6),
   \(d*\mathcal F=0\), since \(d**f=-df=0\). Thus the full Yang–Mills
   equation in these Cartans holds. Equations in the other colour and
   parent directions have zero component; the connection and curvature
   remain in the commuting Cartan subalgebra. The different positive
   constant edge coefficients factor out. There is no \(r\)-component
   curvature, and \(b=1\) is constant, so the internal equation also holds.

2. **Radius and coefficient forces.** Before imposing \(b=1\), the
   four-dimensional base gauge kinetic coefficient is
   \(\kappa_cb\), because the selected dimensional five-dimensional
   couplings are fixed and four-dimensional gauge kinetics are conformally
   invariant. Its \(b\)-variation is proportional to
   \(\operatorname{Tr}\mathcal F^2=0\), separately on each edge. The
   coefficient fields have no body fermion current; their supplied
   selector remains critical at \(c_*\). No unselected coefficient
   dependence of the gauge couplings is introduced.

3. **Relative PQ and the mixed interaction.** In the action's
   anti-Hermitian convention,
   \[
    C_3(F_A)=
       \frac{(\operatorname{Tr}F_A)^2-3\operatorname{Tr}(F_A\wedge F_A)}
                   {8\pi^2}.
    \tag{15}
   \]
   Equations (8),(12) make this four-form vanish pointwise. Hence both
   its PQ Gauss source and its normal/Wilson source vanish. The colour
   current from the mixed variation is proportional to \(dB_{\rm PQ}=0\).
   The mixed boundary variation also vanishes with the prescribed
   tangential \(B_{\rm PQ}=0\). The coupling is retained, not deleted.
   A real sourced \(Q\) has zero PQ current.

4. **Actual graph boundaries, sigma and Wilson field.** The common colour
   connection lies in every admitted endpoint colour algebra, in the
   diagonal stabilizer of the junction sigma, and commutes with the weak
   Wilson connection. Consequently \(F_{r\mu}=0\) and
   \(D_\mu\Sigma=0\). Every spatial and temporal conormal/charge condition
   holds, including the junction equations and the geometric forbidden
   components. The sigma torque and the Wilson force vanish at the
   supplied minimum. There is no independent Higgs varied or held fixed
   in addition to that Wilson field.

5. **Messenger, potential and gravity.** The profile \(v_*(r)\) obeys its
   exact internal massive equation and fixed source conditions; its base
   derivatives vanish for every metric \(g(x,t)\). The potential and
   source energy, including the selected counterterm once, still have
   zero total value and first variation at (14). Thus they produce no
   uncancelled cosmological stress. The remaining stress is (9), already
   included in (13). Its trace is zero, so \(R_g=0\). Since \(b=1\),
   \(g_E=g_J=g\); this also verifies the Jordan \(M^2R_J/2\) term in the
   radius equation. It is not enough merely to check the gauge part of
   that variation.

Every boundary identity in this construction is valid for the full smooth
solution at every time. Its equation-generated initial corner tower
therefore holds automatically. No analytic identity theorem is used.
There is one reduced four-dimensional metric, not a newly imposed
five-dimensional Einstein system.

## 4. Explicit smooth nonanalytic constrained data

For clarity use the standard periods \(2\pi\) on the same torus; fixed
dimensional periods are restored by the corresponding constant coordinate
factors. Let \(\bar\gamma_{ij}=\delta_{ij}\), choose any fixed
\(\tau\ne0\), and prescribe conformal Maxwell fields
\[
 \bar B=0,\qquad
 \bar E=a(x^3)\big(\cos x^3,\sin x^3,0\big),
 \tag{16}
\]
where \(a>0\) is any smooth \(\pi\)-periodic function. Then
\(\operatorname{div}_{\bar\gamma}\bar E=0\): its first two components are
independent of \(x^1,x^2\), and its third is zero. Its mean in each
component vanishes because a shift by \(\pi\) preserves \(a\) and reverses
the sine and cosine. All electric periods are zero. The magnetic periods
are zero because \(\bar B=0\).

A concrete nonanalytic choice is
\[
 a(z)=1+\epsilon h(z),\qquad
 h(z)=
 \begin{cases}
   \exp[-1/\sin^2z],&\sin z\ne0,\\
   0,&\sin z=0,
 \end{cases}
 \qquad 0<\epsilon<1 .
 \tag{17}
\]
This is smooth and \(\pi\)-periodic. Every derivative of \(h\) vanishes at
\(z=0\), but \(h\) is positive arbitrarily close to zero, so it is not
real analytic there. The amplitude has a uniform positive lower bound.
There are infinitely many such admissible amplitudes; the family is not
finite-dimensional.

Set
\[
 \gamma=\psi^4\bar\gamma,\qquad
 K_{ij}=\frac{\tau}{3}\gamma_{ij},\qquad
 E^i=\psi^{-6}\bar E^i,\qquad B^i=0 .
 \tag{18}
\]
The conformal weight makes
\(\operatorname{div}_\gamma E=\psi^{-6}
\operatorname{div}_{\bar\gamma}\bar E=0\), and its flux two-form is unchanged:
\(\iota_E{\rm vol}_\gamma=\iota_{\bar E}{\rm vol}_{\bar\gamma}\).
Thus (10) holds for the Maxwell evolution. The Poynting momentum is zero,
and constant \(\tau\) makes the Einstein momentum constraint vanish.

Since \(|E|_\gamma^2=\psi^{-8}a^2\), the colour energy is
\(\rho=2\kappa_c\psi^{-8}a^2\). The Hamiltonian constraint becomes
\[
 -8\bar\Delta\psi+A\psi^5-\mathcal B(x)\psi^{-3}=0,\qquad
 A=\frac23\tau^2>0,\qquad
 \mathcal B=\frac{4\kappa_c}{M^2}a^2>0 .
 \tag{19}
\]
The source coefficient \(4\kappa_c/M^2\), including the two Cartan norms,
follows from \(R_\gamma+2\tau^2/3=2\rho/M^2\) and
\(R_\gamma=-8\psi^{-5}\bar\Delta\psi\).
The Einstein–Maxwell conformal weights and the \(\psi^{-3}\) source also
agree with the direct derivation in
[Isenberg, Maxwell and Pollack, section 2](https://arxiv.org/abs/gr-qc/0501083).
No gluing or topology change from that paper is used here.

### 4.1 Existence, uniqueness and smooth dependence of the conformal factor

Let \(\mathcal B_-,\mathcal B_+\) be positive lower and upper bounds for
\(\mathcal B\). The positive constants
\[
 \psi_-=(\mathcal B_-/A)^{1/8},\qquad
 \psi_+=(\mathcal B_+/A)^{1/8}
 \tag{20}
\]
are respectively a subsolution and a supersolution of (19). On their
compact interval the nonlinearity
\(F(x,u)=Au^5-\mathcal B(x)u^{-3}\) has
\[
 \partial_uF=5Au^4+3\mathcal B u^{-4}>0 .
 \tag{21}
\]
For an explicit monotone construction choose a constant
\(C\ge\sup_{x,u\in[\psi_-,\psi_+]}\partial_uF\) and iterate
\[
 (-8\bar\Delta+C)\psi_{n+1}=C\psi_n-F(x,\psi_n),
 \qquad \psi_0=\psi_- .
 \tag{22}
\]
The inverse of \(-8\bar\Delta+C\) is order preserving by the maximum
principle. The right side is nondecreasing in \(\psi_n\); the sub/super
inequalities give
\(\psi_-\le\psi_n\le\psi_{n+1}\le\psi_+\).
Uniform elliptic estimates on this positive interval give a convergent
subsequence and then a smooth positive solution by bootstrap. Monotonicity
identifies the full limit. These arguments also cover constant amplitude.

For uniqueness subtract two positive solutions and integrate their
difference against their equation difference. The result is
\[
 8\|\bar\nabla(\psi-\widetilde\psi)\|_2^2+
 \int [F(x,\psi)-F(x,\widetilde\psi)](\psi-\widetilde\psi)=0.
 \tag{23}
\]
Both terms are nonnegative, and (21) forces equality of the solutions.
The linearized operator
\[
 -8\bar\Delta+5A\psi^4+3\mathcal B\psi^{-4}
 \tag{24}
\]
has a strictly positive zeroth-order coefficient. It is an elliptic
isomorphism on the compact torus, giving smooth dependence on \(a\) in
the usual sufficiently high regularity spaces and then in the smooth
topology. This is an actual nonlinear constraint solve, not a linear
pseudoinverse discarding its constant mode.

The constrained data are genuinely nonanalytic for (17). If \(\psi\)
were analytic, (19) would make \(\mathcal B\) analytic; its positive square
root would make \(a\) analytic, a contradiction. Thus the nonanalyticity
is not merely a choice of Maxwell gauge potential.

### 4.2 The family can approach the stationary reference

The construction is not confined to large expanding data. Fix the
nonanalytic \(h\) in (17), and for \(\delta>0\) set
\[
 a_\delta=\delta(1+\delta h),\qquad
 \tau_\delta=\delta\sqrt{6\kappa_c/M^2}.
 \tag{24a}
\]
Then \(\mathcal B/A=(1+\delta h)^2\). The barriers (20) imply
\(\psi_\delta\to1\) uniformly as \(\delta\to0\).
Equation (19), uniform positive bounds and elliptic estimates for the
zero-mean part give convergence in every finite smooth norm. The mean
converges by the barriers. The electric data and their fixed Hodge
potentials tend to zero, \(K_\delta=O(\delta)\), and the metric tends to
the flat torus. Every \(\delta>0\) retains nonanalyticity and exact
constraints. The order-\(\delta^2\) extrinsic-curvature term balances the
ordinary positive gauge energy; no forbidden inverse of the stationary
constant Hamiltonian mode is used. This is a genuine near-reference
family, not an open chart of unrestricted graph data.

## 5. Smooth local development and the full-action theorem

Use the smooth source-free Einstein–Maxwell Cauchy theorem: on a closed
smooth three-manifold, smooth Riemannian metric, extrinsic curvature and
Maxwell data satisfying the Einstein Hamiltonian/momentum and Maxwell
divergence constraints have a smooth globally hyperbolic development on
a nonzero time slab, unique up to the fixed initial diffeomorphism and
Maxwell gauge. In wave coordinates and Maxwell Lorenz gauge the reduced
system is quasilinear hyperbolic; its constraints propagate. The compact
initial slice supplies a common local time, and smooth dependence follows
at each sufficiently high Sobolev order.

A primary precise source is
[Müller and Nowaczyk, section 3.3, Lemmas 3.20–3.21 and Theorem 3.23](https://arxiv.org/pdf/1504.01034),
restricted to their zero-spinor Einstein–Maxwell case. Only that
boundary-free bosonic case is imported. Its normalization is converted by
rescaling the Maxwell field so its stress coefficient is
\(4\kappa_c/M^2>0\). All initial Maxwell constraints have been imposed
explicitly above. No conclusion about a dynamic graph boundary is imported
from that theorem.

Alternatively its local principal reduction can be checked directly here:
the harmonic Einstein equations have wave principal part with Maxwell
stress algebraic in \(f\), while the electric/magnetic Maxwell equations
are a first-order symmetric hyperbolic block with metric first derivatives
as coefficients. Their common first-order reduction has positive
symmetrizer on a spacelike positive-lapse patch. The matter energy identity
and contracted Bianchi identity propagate the initial constraints. There
is no spatial boundary on \(\mathbb T^3\).

Apply this theorem to (18) with the solution of (19). On a short slab,
(10)–(12) give global potentials and the colour connection. Section 3 then
verifies every other full-\(S_2\) equation and boundary condition.
This proves:

**Smooth sector theorem.** Each positive smooth \(\pi\)-periodic amplitude
\(a\), fixed \(\tau\ne0\), and the original fixed positive action inputs
give a smooth full-\(S_2\) solution on a nonzero slab of the original graph
over \(\mathbb T^3\). It has nonzero ordinary colour stress and a dynamical
metric; the amplitude may be nonanalytic. The exact sourced messenger
and all endpoints are retained. Within the embedded Einstein–Maxwell
sector, the development has the usual gauge-fixed uniqueness and
continuous dependence.

This is not uniqueness among every possible unrestricted graph evolution
from those data, because that wider existence/uniqueness theorem is the
remaining task. It is also not a quantum expectation-value construction,
an observed vacuum or cosmology, a fourth-order gravity theorem, or an
open family in all non-Abelian/sigma degrees of freedom. It is an
infinite-dimensional invariant solution sector of the selected action.

## 6. Compatibility-preserving approximation within this sector

Let \(a_N\) be real trigonometric approximations to \(a\) using its
\(\pi\)-periodic Fourier series. For a smooth \(a\), these converge in
every finite \(C^k\) and Sobolev norm. After omitting finitely many small
values of \(N\), they remain positive with a common margin.

Construct \(\bar E_N\) by (16), solve (19) with \(a_N\), and define
\(\gamma_N,K_N,E_N\) by (18). Every approximation satisfies:

- the exact Maxwell divergence equations and both zero-period conditions;
- the exact nonlinear Einstein momentum and Hamiltonian constraints;
- the same faithful graph bundle and diagonal colour identification;
- every internal boundary/corner identity after its exact smooth lift.

The positive bounds (20) and the invertibility (24) give
\(\psi_N\to\psi\) in every finite smooth norm. In particular the initial
Einstein–Maxwell data are uniformly bounded in one sufficiently high
Sobolev norm. The standard quasilinear Cauchy energy estimates therefore
give a common shorter lifespan and convergence of the developments at
each prescribed lower finite order; higher smooth estimates follow by
the corresponding bootstrap. The reconstruction of \(\alpha,\beta\) can
be made in a fixed spatial gauge and is continuous at those orders.
The same convergence holds for the complete lifted graph fields.

Each \(a_N\) is analytic, and elliptic analytic regularity makes \(\psi_N\)
analytic, but the **common lifespan here comes from smooth
Einstein–Maxwell estimates**, not from a claimed uniform complex analytic
width. Analytic radii may shrink. Every graph corner is exact because the
lift is an exact solution for all time, not because a finite list of
regularized Taylor coefficients happened to vanish.

This supplies a concrete constrained density/approximation theorem in a
nonstationary, nonanalytic, spatially varying full-action sector. Its
construction does not require the seven coefficient fields used to solve
the broader Einstein constraint range in the preceding note; those
coefficients stay at their supplied minimum here.

## 7. Why general projections still require a separate proof

### 7.1 The residual finite constraints cannot be projected away

At fixed configuration \(q\), the correct Gauss operator is
\[
 L_q=R_q^*\mathsf M_qR_q,
 \tag{25}
\]
including the sigma pairing, the relative PQ boundary rule and the mixed
canonical improvement. At the stationary reference it has the nine
unbroken zero modes. The inverse on their fixed reference complement is
uniform in a sufficiently small chart, but the full unprojected inverse
need not be.

An explicit local control is a colour \(SU(2)\) subalgebra. Set
\(A_1=\epsilon T_x,\ A_2=\epsilon T_y\) on the base, identically on the
two graph colour factors. A constant \(T_z\) parameter is a zero mode at
\(\epsilon=0\), but
\[
 \|D_A T_z\|^2
   =\epsilon^2\big(\|[T_x,T_z]\|^2+\|[T_y,T_z]\|^2\big)>0
 \tag{26}
\]
for \(\epsilon\ne0\). Its inverse eigenvalue grows as
\(\epsilon^{-2}\). A source of size \(\epsilon\) in this direction can
require a correction of size \(\epsilon^{-1}\). Assigning zero to the
reference pseudoinverse on its kernel and then invoking continuity of the
full inverse is invalid.

The Einstein stationary torus has the parallel issue. A small positive
coefficient-gradient energy on a flat time-symmetric slice has positive
average Hamiltonian source. The periodic linear scalar-curvature map
\(\partial_i\partial_jh_{ij}-\Delta\operatorname{tr}h\) has zero average,
so its pseudoinverse cannot correct that source. A change of expanding
branch or the nonlinear construction in the preceding note is needed.
Ward identities propagate solved constraints; they do not remove these
initial cokernels.

### 7.2 A fixed linear smoothing works only with its genuine intertwining

For one fixed positive self-adjoint spatial operator \(A\), smoothing by
\(S_\epsilon=e^{-\epsilon A}\) commutes with \(A\) and maps into every
power domain. Applying it to both initial data and the full forcing of
\(u_{tt}+Au=f\) preserves the corresponding linear formal corner
recursion. For a fixed gauge Hilbert complex, a compatible Hodge heat
smoothing also intertwines its differential and hence its linear Ward
identity. These are valid fixed-operator facts.

They do not give a smoothing theorem for \(R_q\), a moving sigma current
or its nonlinear conormal. Tangential convolution \(J_\epsilon\) obeys
\[
 J_\epsilon(C(\Sigma)\eta)\ne
        C(J_\epsilon\Sigma)J_\epsilon\eta
 \tag{27}
\]
in general. Smoothing the two sides separately changes the current
equation. A reference graph eigenspace obeys its reference domain, not the
current conormal domain. Correcting Gauss afterwards can change the
source and time jets needed for higher boundary compatibility. None of
these errors is removed by pointwise positivity alone.

### 7.3 A constrained variational route retains useful exact structure

The augmented Coulomb slice and its cross-operator reconstruction are
given in
[FOUNDATION_NONLINEAR_BOUNDARY](FOUNDATION_NONLINEAR_BOUNDARY_2026-09-08.md),
sections 4–6. The cross operator \(R_0^*R_q\) reconstructing temporal gauge
potential from a known velocity is distinct from the positive Gauss
operator (25).

There is a bounded constructive improvement to an arbitrary projection.
First eliminate the complementary temporal potential by the actual
elliptic Gauss solve. Retain the nine finite residual constraints. Choose
finite approximation spaces invariant under the compact reference
stabilizer, for example spectral subspaces of its equivariant reference
operator. Restrict the resulting variational action, including its
topological velocity one-form, to those spaces. If this reduction and
projection are equivariant, the finite-dimensional residual momentum maps
obey exact Noether equations. Zero initial residual charge is then
preserved for invariant forcing.

This observation supplies a finite-constraint mechanism; it is not a
high-order convergence theorem. Natural spatial conormal equations still
hold only in the projected weak variational sense before taking a limit.
Uniform estimates must control the approximation errors in covariant
jets, moving current maps, elliptic reconstructions and their time
derivatives. The full Einstein constraints must be treated in the same
construction if the geometry evolves freely.

## 8. Source compatibility and the limit of zero-past forcing

A projected tangent source need not be a source for the physical
unprojected equations. The required gauge compatibility is a **full weak
spacetime Ward condition**
\[
 \langle J,R_{\rm body}\epsilon\rangle_{\rm bulk+boundary}=0
 \quad\hbox{for every allowed compact-time gauge parameter }\epsilon .
 \tag{28}
\]
It includes any affine conormal source and the sigma torque. For example,
if the variation is written
\(\int E^\mu\delta A_\mu+\int_\partial\Gamma^\alpha\delta A_\alpha+
\int_\partial E_\Sigma\delta\Sigma\), its boundary source identity has
the form
\[
 n_\mu J^\mu_{\rm bulk}
       -D_\alpha J^\alpha_\Gamma+R_\Sigma^*J_\Sigma=0,
 \tag{29}
\]
with the convention fixed by that variational formula. It is not just
bulk divergence-free forcing. The actual mixed \(C_3\) and colour
momentum terms remain part of the bulk identity.

Variations of gauge-invariant bulk functionals with support away from the
graph endpoints provide a nonempty source class satisfying (28); the full
variation, rather than a chosen component of it, must be retained. For
coupled gravity, a separate full diffeomorphism Ward identity is also
required. A prescribed spacetime cutoff in a gauge-invariant functional
is not automatically a diffeomorphism-invariant external source.

For smooth sources vanishing on an initial time neighbourhood, all initial
forced jets and corners can be chosen zero. A forced variational
approximation can exploit this exact fact. It is a useful first source
class, but does not cover arbitrary compatible sources active at the
initial slice. In particular bilinear forces generated by generic
nonzero odd initial data in a finite-Grassmann hierarchy need not be
zero-past. A general initial/source lift must retain the complete
equation-generated jet conditions and the finite constraints.

The nine reference projections are not necessarily the actual stabilizer
at a moving configuration. Their propagation follows from the complete
subsidiary system and complementary Gauss solve, not an unsupported
assertion that every fixed projection is a separately conserved scalar.
If a source violates (28), projecting its offending part away changes the
physical problem.

## 9. Scope after this pass

The dual-pair sector proves genuine smooth nonanalytic full-action
solutions and a constraint- and compatibility-preserving approximation
within an infinite-dimensional spatially varying family. It advances
beyond the finite Bianchi-I ODE and the analytic-only theorem, while
retaining exactly \(S_2\), the actual graph, the sourced messenger and the
original spatial topology.

The unrestricted near-reference smooth theorem still requires a uniform
high-order approximation and forced tangent construction on the moving
gauge/sigma domain, with its full Ward-compatible source class and
initial constraints. The fixed-slice comparison and the finite
Grassmann triangular structure identify how such a proof can proceed;
they do not authorize deletion of its residual constraints or corners.

Independent inline exact arithmetic passed 57 controls: all six basis
two-forms and two mixed forms were tested componentwise for the Lorentz
Hodge square, dual scalar and wedge signs, stress duality, factor-four
colour stress and trace; additional checks cover the conformal weights,
source coefficient, constant barrier inequalities and absence of a zero
Fourier flux mode. These are finite algebra controls. The monotone
elliptic proof and imported smooth Cauchy theorem, not sampling, establish
the solution and approximation results.
