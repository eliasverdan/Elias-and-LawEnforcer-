# A selected scalar--gravity action and its Jordan ADM constraints

7 September 2026. New foundational derivation for the R-independent carrier-only
branch. This note changes no earlier artifact, Card, canon or monolith. The
letter R(g) below denotes spacetime scalar curvature, not the compact reduction
removed in the preceding step. All masses and finite coefficients are selected
matching data. No quantum frame equivalence or full five-dimensional consistent
truncation is asserted.

**Result.** The two-derivative choice F=M^2 b, Z_bb=0 and
Z_AB=M_F^2 delta_AB has a nondegenerate scalar--metric Legendre map for b>0,
M^2>0 and M_F^2>0. Its Einstein-frame scalar metric is positive and gives one
radion plus the 312 retained coefficient coordinates. The Jordan ADM momenta,
their exact inverse and both gravitational constraints are written below.
The first-class hypersurface algebra is that of a four-dimensional covariant
scalar--gravity action, with gauge Gauss terms retained. Fermionic kinetic
connections shift the scalar momenta; their Dirac brackets carry the connection
curvature. Those finite algebraic facts do not by themselves complete the
continuum moving-boundary fermionic Dirac bracket or the quantum BV problem.

## 1. A definite leading action and its conventions

Use signature (-,+,+,+), units hbar=c=1, b=L/L0>0 dimensionless and the 312
dimensionless real coordinates c^A of the implemented coefficient chart.
Choose M=M_4>0 and M_F>0. The leading scalar--gravity action is

\[
 S_{J,2}=\int_X\sqrt{-g}\left[
 \frac12F(\phi)R(g)-\frac12Z_{IJ}(\phi)
     g^{\mu\nu}D_\mu\phi^I D_\nu\phi^J-V_J(\phi)\right]
       +S_{\rm graph,remaining}+S_{\partial},
 \tag{1}
\]
\[
 \phi=(b,c^1,\ldots,c^{312}),\qquad
 F=M^2b,\quad Z_{bb}=Z_{bA}=0,\quad Z_{AB}=M_F^2\delta_{AB}.
 \tag{2}
\]

The displayed c fields are gauge singlets in their reference support frame;
their dressed graph insertions retain the actual enlarged endpoint covariance.
Additional bosonic scalar coordinates, such as the boundary sigma and the
graph A_y/PQ-messenger coordinates, may be included in phi when applying the
general formulas below. Their kinetic blocks are those of the supplied
positive graph action and must be counted once. Positive bulk gauge densities,
positive boundary sigma metric and a positive PQ kinetic coefficient are
explicit premises. They do not follow from the compact Lie algebra alone.

S_graph,remaining denotes the actual covariant gauge, graph-fermion and PQ
terms in the common action, with the selected coefficient kinetic connection
and source/domain maps. Its construction uses the same base metric and fixed
reference graph charts, not an independent base graviton for each edge.
Spatial ADM formulae below first derive the scalar--metric block exactly.
They then specify how properly reduced matter momenta and Gauss constraints
enter; they do not replace the graph's source-supported domain by a new one.

S_boundary supplies the nonminimal Gibbons--Hawking--York term appropriate
to fixing the induced metric and phi at a spacetime boundary. For the ADM
derivation take closed spatial slices and fixed temporal boundary data, or
use compactly supported smearings and retain the corresponding surface
charges. No spatial boundary integral is silently discarded in a problem
with nonzero boundary flux.

On a non-null smooth boundary component this term is
integral epsilon sqrt(|h|) F K_boundary, with outward unit normal of squared
norm epsilon and the same extrinsic-curvature convention. Corners, when
present, require their corresponding joint terms.

At this stage F and Z in (2) are the definition of a reduced four-dimensional
model. Fixed physical graph parameters are specified at L0. Their subsequent
b dependence is part of that model; holding all dimensionless Card parameters
fixed while changing L is a different prescription unless justified explicitly.

## 2. Einstein frame: a positive radion despite Z_bb=0

For F>0 use the covariant field redefinition
g^E_mu nu=(F/M^2)g_mu nu=b g_mu nu. Up to the properly transformed boundary
term, the action becomes

\[
 S_{E,2}=\int\sqrt{-g_E}\left[
 \frac{M^2}{2}R(g_E)-\frac12\mathcal G^E_{IJ}
       D\phi^I\cdot_E D\phi^J-U(\phi)\right]+\cdots,
\]
\[
 \mathcal G^E_{IJ}=\frac{M^2}{F}Z_{IJ}
       +\frac{3M^2}{2F^2}F_I F_J,
 \qquad U=\frac{M^4}{F^2}V_J=\frac{V_J}{b^2},
 \qquad F_I=\partial_I F.
 \tag{3}
\]

Consequently

\[
 ds^2_{\rm scalar,E}=
 \frac{3M^2}{2b^2}\,db^2+\frac{M_F^2}{b}\sum_A(dc^A)^2,
 \qquad r=\sqrt{\frac32}M\log b.
 \tag{4}
\]

This is positive definite for every finite b>0. The Einstein graviton has
coefficient M^2>0. Thus Z_bb=0 is not a nondynamical radion or a kinetic ghost:
its kinetic energy comes from the scalar--metric mixing. Positivity is a
two-derivative kinetic statement. A potential instability, a curvature-induced
fluctuation instability on a rolling background, or the omitted interacting
domain problem is not excluded by it.

The target geometry is also explicit. Set z=sqrt b and
x^A=M_F c^A/(sqrt(6)M); then

\[
 ds^2_{\rm scalar,E}=6M^2\frac{dz^2+\sum_A(dx^A)^2}{z^2}.
 \tag{5}
\]

For the unrestricted coefficient-coordinate chart this is hyperbolic
313-space, with sectional curvature -1/(6M^2) and scalar curvature
-313(312)/(6M^2)=-16276/M^2. This derived target curvature belongs to the
selected action (2); it is not the curvature of the original metric fibre.
The positive scalar target need not be flat, and its negative sectional
curvature is not a negative kinetic norm.

## 3. Direct Jordan ADM decomposition

Write

\[
 ds^2=-N^2dt^2+\gamma_{ij}(dx^i+N^i dt)(dx^j+N^jdt),
 \quad K_{ij}=\frac1{2N}(\dot\gamma_{ij}-D_iN_j-D_jN_i),
\]
\[
 v^I=n^\mu D_\mu\phi^I,
 \qquad n=N^{-1}(\partial_t-N^i\partial_i),\quad v_F=F_Iv^I.
 \tag{6}
\]

Use R_4=R_3+K_ij K^ij-K^2+2 nabla_mu(n^mu K-a^mu), with
a_i=D_i log N. Multiplication by F/2 and integration by parts gives
-K v_F+a^iD_iF. On a closed spatial slice the lapse-gradient term obeys
integral sqrt(gamma) D_iN D^iF=-integral N sqrt(gamma) D_iD^iF.
The resulting scalar--gravity Lagrangian density is

\[
 \mathcal L=N\sqrt\gamma\left[
 \frac F2({}^{(3)}R+K_{ij}K^{ij}-K^2)-Kv_F
 +\frac12 Z_{IJ}v^Iv^J
 -\frac12Z_{IJ}D_i\phi^I D^i\phi^J-V_J-D^2F\right].
 \tag{7}
\]

The -D^2F in (7) is not to be dropped merely because it is a slice divergence:
it is multiplied by the variable lapse N. This term produces +sqrt(gamma)D^2F
in the Hamiltonian constraint below.

The momenta, with density weight one, are

\[
 \pi^{ij}=\frac{\sqrt\gamma}{2}
   [F(K^{ij}-\gamma^{ij}K)-\gamma^{ij}v_F],
 \qquad p_I=\sqrt\gamma[Z_{IJ}v^J-F_I K],
\]
\[
 \pi=\gamma_{ij}\pi^{ij}
       =-\sqrt\gamma F K-\frac32\sqrt\gamma v_F.
 \tag{8}
\]

These formulas concern the bosonic block. Fermionic first-order terms shift
the momenta as in section 6; using that shift gives the full kinetic inversion.
Define

\[
 \Delta_{IJ}=Z_{IJ}+\frac3{2F}F_I F_J,
 \qquad \widetilde p_I=p_I-\frac{F_I}{F}\pi.
 \tag{9}
\]

The exact inverse is

\[
 v^I=\frac1{\sqrt\gamma}(\Delta^{-1})^{IJ}\widetilde p_J,
 \quad K^{ij}_{\rm TF}=\frac2{\sqrt\gamma F}\pi^{ij}_{\rm TF},
\]
\[
 K=-\frac1{\sqrt\gamma F}
    \left[\pi+\frac32F_I(\Delta^{-1})^{IJ}\widetilde p_J\right].
 \tag{10}
\]

For (2),

\[
 \Delta_{bb}=\frac{3M^2}{2b},\quad
 \Delta_{AB}=M_F^2\delta_{AB},\quad\Delta_{bA}=0,
\]
\[
 v_b=\frac{2b}{3M^2\sqrt\gamma}(p_b-\pi/b),\qquad
 v^A=\frac{p_A}{M_F^2\sqrt\gamma},\qquad
 K=-\frac{p_b}{M^2\sqrt\gamma}.
 \tag{11}
\]

The last equality follows also directly from p_b=-sqrt(gamma)M^2 K.
All six metric velocities and all 313 scalar velocities can therefore be
reconstructed for N nonzero and F>0. Lapse and shift still have their usual
primary zero momenta. Their degeneracy is required by diffeomorphism symmetry;
there is no extra scalar degeneracy in (11). Equivalently
G^E=(M^2/F)Delta, so the kinetic tests in (3) and (9) agree.

## 4. The constraints, including their spatial derivative term

Legendre transformation yields

\[
 H=\int_\Sigma (N\mathcal H_\perp+N^i\mathcal H_i)
     +\text{Gauss and primary constraints},
\]
\[
 \mathcal H_\perp^{g\phi}=
 \frac2{\sqrt\gamma F}(\pi^{ij}\pi_{ij}-\tfrac12\pi^2)
 +\frac1{2\sqrt\gamma}(\Delta^{-1})^{IJ}
                   \widetilde p_I\widetilde p_J
\]
\[
 \hspace{14mm}+\sqrt\gamma\left[
 -\frac F2{}^{(3)}R+D^2F
 +\frac12 Z_{IJ}D_i\phi^I D^i\phi^J+V_J\right],
 \qquad
 \mathcal H_i^{g\phi}=-2\gamma_{ij}D_k\pi^{jk}+p_I D_i\phi^I.
 \tag{12}
\]

For the neutral b,c sector D_i is the ordinary scalar derivative. For charged
matter the covariant expression belongs to the gauge-covariant momentum
constraint, whose relation to ordinary spatial diffeomorphisms is stated
below. The momentum constraint follows by integrating pi^{ij} times the shift
Lie derivative of gamma and p_I times the scalar shift, not by ignoring the
F-derivative mixing already present in pi,p.

In particular the selected b,c Hamiltonian is

\[
 \mathcal H_\perp^{g,b,c}=
 \frac2{M^2b\sqrt\gamma}(\pi^{ij}\pi_{ij}-\tfrac12\pi^2)
 +\frac b{3M^2\sqrt\gamma}(p_b-\pi/b)^2
 +\frac1{2M_F^2\sqrt\gamma}\sum_Ap_A^2
\]
\[
 \hspace{10mm}+\sqrt\gamma\left[
 -\frac{M^2b}{2}{}^{(3)}R+M^2D^2b
 +\frac{M_F^2}{2}\sum_A|Dc^A|^2+V_J\right],
\]
\[
 \mathcal H_i^{g,b,c}=-2\gamma_{ij}D_k\pi^{jk}
                     +p_bD_i b+\sum_Ap_A D_i c^A.
 \tag{13}
\]

The remaining graph energy, momentum and Gauss densities are added once,
with the same lapse and shift on X. The internal coordinate is a field label
for this four-dimensional action. Interactions may be nonlocal along the
graph, such as a gauge-invariant Wilson functional, while remaining local
and covariant on X; that fact does not create an additional base lapse.

As an independent check, use gamma_E=b gamma. On the canonical spatial
phase space the Liouville form gives pi_E^{ij}=pi^{ij}/b and
p_b^E=p_b-pi/b. The Einstein lapse is N_E=sqrt b N. If lapse momentum is
also retained in an extended phase space, the corresponding complete point
transformation requires

\[
 p_{N_E}=p_N/\sqrt b,\qquad
 p_b^E=p_b-\pi/b-\frac{Np_N}{2b}.
 \tag{14}
\]

The simpler expression is valid only on p_N=0 or with lapse treated as a
multiplier. Thus no uncorrected Weyl transformation is asserted to be
canonical on an extended lapse phase space. The conformal transformation of
the three-curvature in the Einstein Hamiltonian contributes a b-gradient
term which cancels the Einstein radion-gradient term, leaving exactly
M^2 D^2b in (13). These are classical comparisons of the directly derived
Jordan formula, not a statement about path-integral Jacobians or quantum
frame equivalence. The scalar--tensor Hamiltonian structure and its exceptional
degenerate branch are treated independently in
[Zhang and Ma](https://arxiv.org/abs/1107.5157); (8)--(13) derive the present
normalization and multi-scalar case without importing a frame assumption.

## 5. Hypersurface algebra and graph gauge constraints

Use canonical brackets for gamma,pi and phi,p, and the appropriately reduced
graded bracket when fermions are present. Closed slices or compact smearings
are assumed in this paragraph. In the pure scalar--gravity block,

\[
 \{D[v],D[w]\}=D[[v,w]],\quad
 \{D[v],H[N]\}=H[\mathcal L_vN],
\]
\[
 \{H[N],H[M]\}=D[\gamma^{ij}(N\partial_jM-M\partial_jN)].
 \tag{15}
\]

Here H and D are the smearings of (12). This can be checked directly by
varying the curvature and D^2F terms: the lapse-gradient contributions from
F cancel the derivatives produced by the trace-shifted scalar momentum,
leaving (15). A second derivation follows from the nondegenerate covariant
action (1): its tangential and normal deformations compose as hypersurface
deformations, and the Legendre inverse (10) maps them to the Hamiltonian
generators. The field-dependent structure function is gamma^{ij}. No new
lambda selection or modified spacetime cone is being inferred from this
classical closure. The resulting local scalar--metric count is two graviton
polarizations plus 313 scalar coordinates, before adding the graph sectors
and imposing their gauge constraints. This is a count in the selected
two-derivative theory, not a claim about its full physical mass spectrum.

To state the gauge extension without conflating momentum constraints, choose
delta_epsilon A_I=D_I epsilon and delta_epsilon matter=-epsilon^a T_a matter.
The graph Gauss generator includes the bulk pairing of canonical electric
momentum with D_I epsilon (I includes base spatial and internal directions),
the scalar/fermion moment maps, and the actual boundary sigma/PQ charges.
Integrating by parts gives bulk -D_I E^I plus charge, together with its
endpoint electric flux. The allowed independent K endpoint parameters act
on the sigma; their boundary charges must be retained. Projecting every
endpoint parameter to the reference diagonal SM group changes this generator.
The relative PQ parameters vanish in the fixed endpoint trivializations.

Let D_true[v] generate ordinary spatial Lie derivatives of all tensors and
bundle fields in a chosen frame. Define

\[
 D_{\rm cov}[v]=D_{\rm true}[v]-G[v^iA_i].
 \tag{16}
\]

For example its gauge-field momentum density contains E^j F_ij, with the
internal component E^r F_ir and the corresponding matter covariant momenta
when the fields live on the graph. The complete base algebra can then be
written

\[
 \{H[N],H[M]\}=D_{\rm cov}[w]
       =D_{\rm true}[w]-G[w^iA_i],\qquad
 w^i=\gamma^{ij}(N\partial_jM-M\partial_jN),
\]
\[
 \{G[\epsilon],H[N]\}=0,\qquad
 \{G[\epsilon],G[\eta]\}=-G[[\epsilon,\eta]],
\]
\[
 \{D_{\rm true}[v],H[N]\}=H[\mathcal L_vN],\quad
 \{D_{\rm true}[v],G[\epsilon]\}=G[\mathcal L_v\epsilon],\quad
 \{D_{\rm true}[v],D_{\rm true}[w]\}=D_{\rm true}[[v,w]].
 \tag{17}
\]

Equivalent conventions absorb the displayed Gauss term into the momentum
constraint. The choice must be consistent; dropping it while claiming the
generator is an ordinary Lie derivative is incorrect. Boundary charges can
modify the algebra of noncompact smearings; (17) is the constraint algebra
on the stated closed/compact-support setting with the completed internal
boundary generator.

The minus sign in the Gauss--Gauss bracket uses the ordinary matrix Lie
bracket and the explicit convention delta A={A,G[epsilon]}=D epsilon above.
At one SU(2) matrix point its gauge part is
G[epsilon]=-epsilon dot(A cross E), which checks this sign directly.
Changing to generators that give delta A=-D epsilon reverses the corresponding
Gauss convention; one must transform (16)--(17) consistently.

For the full matter extension, these conclusions require the supplied action
to be gauge and base-diffeomorphism invariant, with the actual boundary
fields and covariant kinetic connections transformed together. The principal
constraint symbols and the local classical Noether algebra then obey (17).
This formal canonical result does not prove the analytic existence of the
unrestricted moving-domain initial-boundary problem, a global gauge slice,
or anomaly freedom of a quantum constraint representation.

## 6. Fermionic second-class constraints and target curvature

Already the symmetrized first-order fermion kinetic term gives second-class
constraints. In a local densitized, canonically normalized complex frame chi,
choose the graded bracket convention

\[
 \{\chi_a(x),\chi_b^\dagger(x')\}_D=-i\delta_{ab}\delta(x,x').
 \tag{18}
\]

It results from eliminating the momentum constraints of
i(chi^dagger dot chi-dot chi^dagger chi)/2. In an unnormalized component their
matrix is proportional to i sqrt(gamma)K; its inverse requires positive,
invertible K and fixed rank. In the graph, the correct source-supported trace
relation and all augmented coordinates must be retained when constructing
this reduction. A finite matrix inverse is not by itself an inverse for the
full constrained boundary operator.

For the symmetrized varying-K action, the canonical frame has the anti-Hermitian
coefficient connection
Omega_I dc^I=(S^{-1}dS-dS S^{-1})/2, S=K^{1/2}. Its time term includes
i chi^dagger Omega_I chi dot phi^I. Consequently

\[
 J_I=i\chi^\dagger\Omega_I\chi,\qquad
 p_I=p_I^{\rm bos}+J_I,\qquad \Pi_I=p_I-J_I,
\]
\[
 \{\Pi_I,\Pi_J\}_D
     =i\chi^\dagger\mathcal F_{IJ}\chi,\qquad
 \mathcal F=d\Omega+\Omega\wedge\Omega.
 \tag{19}
\]

For proof, the derivative pieces are
partial_I J_J-partial_J J_I and
{J_I,J_J}_D=i chi^dagger[Omega_I,Omega_J]chi. Their sum gives (19).
The scalar kinetic block in (12) therefore uses

\[
 \widetilde\Pi_I=\Pi_I-(F_I/F)\pi
 \tag{20}
\]

in a properly chosen gravitational/fermionic canonical frame. One must use
the curvature bracket (19) and its mixed brackets, or keep canonical p_I and
all explicit connection terms. Declaring Pi_I to commute would discard a
real interaction of the selected action, and can spoil the constraint algebra.
The c-space connection is not a new independent flavour gauge field, so its
curvature does not add a new flavour Gauss constraint.

The gravitational spin connection also contributes to canonical momenta.
A tetrad derivation must keep its local Lorentz constraints and perform the
usual spinor densitization/frame reduction consistently; one cannot apply
(20) to raw tetrad momenta while discarding those terms. In a metric or reduced
tetrad canonical presentation pi denotes the resulting gravitational momentum.
The scalar--gravity formulas (8)--(13) are exact on the zero-fermion bosonic
subspace; equations (18)--(20) describe the mandatory extension once that
canonical fermionic reduction is supplied. They do not claim to have inverted
all moving source/trace constraints for arbitrary interacting backgrounds.

The prerequisites are fixed rank and uniform positivity of the retained
kinetic blocks on the working field patch, compatible domains/trace maps,
the correct conjugate neutral cap and Real structure, and a well-defined
graded symplectic reduction. The Majorana sector uses its Real/Pfaffian
description or one redundant Nambu half-action, not both as extra species.
The classical reduced algebra is separate from orienting its global
determinant/Pfaffian line and proving the full quantum BV identity.

## 7. A selected potential and the limited local stabilization claim

For a simple declared input use the radius part

\[
 V_{J,\rm rad}(b)=b^2\left[\rho_\Lambda+
              \frac34M^2m_r^2(\log b)^2\right],
\]
\[
 U_{\rm rad}(r)=\rho_\Lambda+\frac12m_r^2 r^2.
 \tag{21}
\]

Thus b=1 is a local Einstein-frame radius minimum if m_r^2>0 in this isolated
sector. Add the already supplied coefficient potential V_C(c) in the Jordan
frame and, if selected, the Wilson functional
kappa (w-w_*)^2/(L0^4 b^4). Their Einstein contributions are

\[
 U_C=V_C/b^2,\qquad
 U_W=\kappa(w-w_*)^2/(L0^4 b^6).
 \tag{22}
\]

If V_C(c_*)=0, dV_C(c_*)=0 and its Hessian is positive, these terms have no
radion tadpole at c_*,w_*. They do not by themselves select c_*,w_* or their
curvatures: those are input targets. In particular the source-induced PQ
background energy generally depends on b and shifts the radius equations.
The root common-action construction supplies its proposed finite reference
counterterms and barrier; those choices must be included before asserting a
stationary solution or a positive coupled Schur complement.

For a general total potential U, a physical constant-background scalar mass
matrix is G_E^{-1} Hess(U) at a stationary solution, including all mixing and
the kinetic terms of any retained profile. If a sourced Q profile is minimized
as b varies, the static Hessian is a Schur complement and its kinetic response
also changes the radion normalization. Hence m_r in (21) is an input coefficient,
not automatically a physical pole mass. Homogeneous rolling backgrounds
add the field-space curvature contribution to fluctuation equations. No
global vacuum, cosmological solution or full five-dimensional solution is
deduced from the simple input (21).

## 8. Restricted five-dimensional motivation and equations it omits

On one fixed dimensionless interval r, consider only the ansatz

\[
 ds_5^2=g_{\mu\nu}(x)dx^\mu dx^\nu+L0^2 b(x)^2dr^2,
 \qquad\partial_r g=\partial_r b=0,
 \qquad g_{\mu r}=0.
 \tag{23}
\]

A direct warped-product calculation gives

\[
 R_5=R_4-2b^{-1}\Box_g b,\qquad
 \sqrt{-g_5}=L0 b\sqrt{-g}.
 \tag{24}
\]

Substituting (23) in a sum of five-dimensional Einstein actions on the two
edges and integrating r gives (2), up to the boundary term, with
M^2=sum_e M_{5,e}^3 L0 length(bar I_e). This equality is only a motivation
under the displayed ansatz and weights. Localized Einstein terms, warp
profiles or further thresholds change F. In the selected four-dimensional
action M is a matched coefficient, not a value derived from the old Card.

The uncontracted five-dimensional Einstein tensor displays what a reduced
variation can miss:

\[
 G^{(5)}_{\mu\nu}=G^{(4)}_{\mu\nu}
       -b^{-1}(\nabla_\mu\nabla_\nu b-g_{\mu\nu}\Box b),
\]
\[
 G^{(5)}_{rr}=-\tfrac12L0^2 b^2R_4,
 \qquad G^{(5)}_{\mu r}=0.
 \tag{25}
\]

In empty bulk these equations can be reproduced by the restricted reduced
action: variation of b imposes R_4=0 and variation of g gives the first
equation. That special check is not a proof of consistent reduction with the
actual graph matter and endpoints. The graph generally has r-dependent
stress tensors; the left sides of (25) cannot match arbitrary T_mu nu(x,r)
and T_rr(x,r) pointwise. Reduced variation tests weighted integral equations,
not every discarded r-profile. Setting g_mu r=0 also omits its equation,
which requires T_mu r=0 in this ansatz. Gauge/matter momentum flow can violate
that condition.

Moreover, r-independent g has zero normal extrinsic curvature at an interval
endpoint. The corresponding five-dimensional Israel/junction equations
would require the actual brane stress to satisfy that zero-curvature matching;
generic sigma, source, tension and matter stresses do not. Warping, nonzero
normal metric derivatives, additional geometric modes or extra matching data
may be required. The independent edge equations and their junction equations
are stronger than the common integrated four-dimensional equations. Thus (1)
is a legitimate supplied four-dimensional EFT candidate; it has not been
proved to be an exact truncation of the complete five-dimensional graph.

## 9. Higher curvature is retained perturbatively

Retain matched local terms such as

\[
 S_4=\int\sqrt{-g}\,[c_C C_{\mu\nu\rho\sigma}^2+c_R R(g)^2
                 +c_E E_{\rm GB}+\text{other allowed EFT terms}].
 \tag{26}
\]

They are perturbative derivative corrections in a specified low-energy
expansion, not part of an exact four-derivative propagator declared ghost-free
by (3). For example expanding a corrected denominator as
(M^2p^2+c p^4)^{-1}=(M^2p^2)^{-1}-c/M^4+... is an EFT insertion; resumming
it and assigning every additional root a physical particle changes the theory
being claimed. The expansion requires |c|p^2/M^2 small, together with the
curvature/gradient bounds of the complete EFT and its cutoff. If a matched
new pole lies within the intended regime, it must be treated explicitly;
order reduction cannot remove an independently established light state.

The leading ADM constraints above are therefore the two-derivative ones.
Corrections to equations/observables and constraints are organized consistently
at the retained EFT order, including matter and finite counterterms. Exact
Ostrogradsky variables, a scalaron identification or an exact spin-two pole
are not added from (26) alone. General gravitational EFT and perturbative
constraints are developed respectively by
[Donoghue](https://arxiv.org/abs/gr-qc/9405057) and
[Simon](https://doi.org/10.1103/PhysRevD.41.3720).

The completed result is the explicit scalar--gravity sector, its positive
Einstein target and direct Jordan constraints, with the precise canonical
connection terms the graph fermions require. It leaves the actual fully
moving interacting boundary symplectic reduction, all-background causal
well-posedness, finite reference-vacuum matching and quantum gravity as
separate obligations of the chosen common action.

Validation: six independent identities in the selected trace/radion/coefficient
Legendre block were also evaluated as sparse Laurent polynomials with exact
rational coefficients in seven formal variables. They check H_kin=L_kin,
the b and trace velocity inverses, and all three differentiated trace/scalar
momenta. They are coefficient identities, not numerical sampling; the general
matrix derivation is equations (8)--(10). The Gauss sign was independently
checked by the finite SU(2) canonical generator stated after (17).
