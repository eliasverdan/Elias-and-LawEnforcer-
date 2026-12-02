# A common augmented graph operator and its physical scope

7 September 2026. New construction using the declared graph/Card conventions. This supplies a self-adjoint spectral realization for the charged fermion kinetic/mass boundary problem, an explicit doubled Real extension, and a common positive heat-operator interface with the existing gauge realization. It is a local flat/trivial-bundle completion; it does not derive a graph from the metric fibre or fix its global determinant-line orientation.

## 1. Charged fermions: include the boundary kinetic states

Take finitely many compact intervals of positive length, Hermitian bounded bulk masses M_e, and the physical KK differential expression

D_y = [[0,-partial_y-M_e],[partial_y-M_e,0]].

The two components are physical four-dimensional left/right profile amplitudes. At each endpoint with outward sign epsilon, choose source and complementary trace

left source: x=L, y=epsilon R;
right source: x=R, y=-epsilon L.

Collect one full source half at every endpoint in C^d, including far endpoints and the junction. In this fermion construction the high and long junction traces remain independent and their coupling is B; no additional junction continuity reduction is imposed. Unitary rotations of endpoint polarizations are allowed; the actual Wilson matrix specifies such a rotation. On the maximal edgewise H^1 domain, these trace maps are surjective jointly and obey, with inner products antilinear in their first argument,

<psi,D_y phi>-<D_y psi,phi> = -<x_psi,y_phi>+<y_psi,x_phi>.

Let K=K^dagger>0 be the complete physical boundary kinetic length matrix and B=B^dagger the boundary mass/bridge matrix. The supplied positive Card determines these entries after restoring L. Set

H_K = direct_sum_e L^2(e;C^(2r_e)) direct_sum (C^d,K),
Dom D_K = {(psi,v): psi edgewise H^1, v=x_psi},
D_K(psi,v) = (D_y psi, K^-1[B x_psi+y_psi]).                 (1)

The operator domain in (1) is independent of the eigenvalue. Its eigen-equation produces

y+B x-lambda K x=0.                                        (2)

Thus boundary kinetic terms give a linear eigenparameter relation after eliminating a boundary state; they do not require an eigenparameter-dependent domain in the enlarged space. The boundary state is the trace of the same field, not a separately counted new fermion.

The bulk Green form cancels the boundary component's Green form exactly. To prove maximality, apply the adjoint definition first to interior test functions, giving edgewise H^1 regularity; then vary x and y independently. The coefficient of y forces the adjoint boundary coordinate to equal x, and the coefficient of x gives precisely the second component in (1). Hence Dom D_K^*=Dom D_K. The domain is dense: arbitrary boundary states can be approximated by thin H^1 endpoint functions whose L^2 norm tends to zero. Compactness follows from the graph-norm H^1 estimate on compact edges and finite dimensionality of the boundary state. Therefore D_K is self-adjoint with compact resolvent.

These are direct Green-form/adjoint arguments, consistent with the enlarged-Hilbert-space method for eigenparameter boundary problems; compare [Guldu's Dirac construction](https://arxiv.org/abs/1409.3732). They do not rely on the false implication that a Hermitian matrix at each Euclidean momentum alone specifies a closed physical operator.

For a different construction that imposes a common junction source subspace V with isometry J, first restrict the maximal domain by x_all in V, and then set x=J^dagger x_all, y=J^dagger y_all. The orthogonal complementary y remains free and drops out of the Green form. Joint surjectivity and the adjoint proof are then applied on that restricted maximal domain. Reducing the number of source variables without this domain restriction would invalidate the proof.

For semidefinite K, put only Ran K in the boundary Hilbert space and impose P_kerK(Bx+y)=0 algebraically. This is a separate maximal-relation construction on a fixed rank stratum. The current fermion Card has strictly positive active kinetic matrices, so (1) suffices for it. A changing rank must not be treated by K^-1 on its kernel.

## 2. The v2 signs follow from this physical domain

At lambda=iq, q>0, define Rhat=iR. The bulk equation becomes exactly

partial_y [L,Rhat]^T = [[M,q],[q,-M]][L,Rhat]^T.

This is the raw growing/decaying transfer in the current engines. Suppose a Dirac bridge B couples opposite source chiralities. Multiplying the left-source boundary equation by i and expressing the right source as Rhat gives

yhat_L+B_LR xhat_R+q K_L x_L=0,
yhat_R+B_RL x_L-q K_R xhat_R=0.                            (3)

Here yhat_L=epsilon Rhat and yhat_R=-epsilon L. Equation (3) is the v2 charged sign rule: the right kinetic coefficient changes sign in this helicity frame. B_RL=B_LR^dagger in the physical domain. Keeping a positive right kinetic coefficient in that same frame would change the physical boundary problem. No Card number is changed by (3).

For the charged Card, define chi=+1 on physical left source slots and -1 on right source slots, with the corresponding bulk grading. K commutes with chi and B anticommutes with it. The trace maps satisfy x(chi psi)=chi x(psi), y(chi psi)=-chi y(psi). Thus the augmented grading chi_hat preserves the domain and anticommutes with D_K.

The physical flat-space one-particle Hamiltonian at three-momentum k is

H(k)=D_K tensor I_2-chi_hat tensor (sigma dot k),
H(k)^2=D_K^2 tensor I_2+|k|^2 I.                          (4)

It is self-adjoint and has the expected relativistic dispersion. Formula (4) also fixes a carrier-counting trap: the two Pauli spin states accompany the two left/right KK components. Tensoring a four-component spacetime Dirac spinor with both KK chiral components without a projection would double the physical carrier.

The positive Euclidean magnitude operator is P=-partial_E^2+D_K^2, with the two-spin multiplicity of (4). Its square domain is

Dom D_K^2={u in Dom D_K : D_K u in Dom D_K}.

An independently invented Robin condition is not a substitute for this square domain.

## 3. An explicit local neutral Real lift

Start with a charged profile space and its complex-conjugate copy. On the doubled bulk choose diag(D_y,-bar(D_y)), with source traces x_N=(x,bar x) and complementary traces y_N=(y,-bar y). The antiunitary particle-hole map C exchanges the two copies and conjugates. Thus x_N(Cu)=C x_N(u), y_N(Cu)=-C y_N(u).

Include the two-spin antisymmetric tensor epsilon_2=[[0,1],[-1,0]]. For the actual complex symmetric all-left mass matrix M_loc define

Delta=bar(M_loc) tensor epsilon_2, Delta^T=-Delta,
B_N=[[0,Delta],[Delta^dagger,0]],
K_N=diag(K tensor I_2,K^T tensor I_2).                     (5)

More general number-conserving Hermitian blocks appear as diag(B,-B^T). The boundary operator is K_N^-1(B_N x_N+y_N), on the trace domain v_N=x_N. The pairing is a bounded Hermitian perturbation of the augmented boundary operator at each fixed positive K. It preserves self-adjointness. Direct calculation gives

C K_N C^-1=K_N, C B_N C^-1=-B_N,
C D_N C^-1=-D_N,

with the last relation including the doubled bulk and its domain. This supplies a definite local Real family, rather than an opaque identifier.

At lambda=iq, the boundary pencil i(B_N-iqK_N), restricted to the epsilon_2 eigenvalue -i, is

[[qK,bar(M_loc)],[-M_loc,qK^T]].                            (6)

This is exactly the kinetic/mass block of the accretive neutral engine. The fixed particle-hole maps S1,S2 in the existing proof transport the remaining response blocks into that all-left frame. The companion checker verifies (5)-(6) on the loaded Card. The second spin/Nambu sheet is constrained by the Real action; it must not be counted as an additional independent Majorana fermion.

This local lift does not prove an identification on arbitrary faithful quotient bundles. A complete gauge-covariant domain transport must use the conjugate representation on the hole space. A Pfaffian orientation may be fixed continuously on an invertible contractible parameter patch. Around loops, the sign requires determinant-line holonomy/mod-two spectral flow; pointwise spectral pairing does not choose it. The physical QCD topological character must still be matched separately, as developed in the protected-phase note.

## 4. Bosons, ghosts and a common heat interface

The existing full-Wentzell and uniform-resolvent audits already supply the transverse gauge operator on a fixed PSD rank stratum. Its states are bulk A and boundary eta in Ran K_g, with

gamma A+Z E=j eta,
P_kerK_g j^dagger E=0,
A_g(A,eta)=(-D_5^2 A,K_g,R^-1 P_R j^dagger E).

The closed positive form and compact-resolvent self-adjointness are established there for K_g,Z>=0. Its Euclidean operator is q^2+A_g. Ghost/exact/A5 domains must be the corresponding paired domains, not independently selected boundary conditions. The [other-sector proof](OTHER_SECTOR_CONTROL_2026-09-07.md), section 6, exhibits an omitted finite Gaussian measure factor in the historical raw quartet. Use its explicit normalized auxiliary/ghost measure with the corrected action. The Ward identity alone does not choose that measure. Constant flat-background cancellation is not a variable-background Ward theorem.

For each fixed background and rank stratum, take the direct sum of these positive bosonic operators and the fermionic squares with the physical carrier projections. A common proper-time cutoff applies to that direct sum. The statistics-weighted one-loop action is

Gamma^(1)=-(1/2) integral_(Lambda^-2)^infinity dt/t
          [Tr_b e^-tP_b-2Tr_ghost e^-tP_ghost-Tr_Dirac e^-tP_Dirac
           -(1/2)Tr_Nambu e^-tP_Nambu],                  (7)

with a consistent action-derived trace convention. The last coefficient assumes a full redundant Nambu determinant and Pfaffian reduction; if a reduced Majorana trace is used instead, it must be translated, not halved twice. Zero modes, gauge volumes and a residual measure are separate from (7). The existing lepton weights are retained in the relative-function proofs.

A positive spectral action c_spec Tr f(P/Lambda^2) is a separate bosonic action postulate. It is not equation (7): its sign, cutoff weights and statistics differ. A common positive operator does not identify these two functionals.

## 5. Spectral dimension: a missing physical bridge

For a finite graph with regular first-order bulk coefficients and finite-dimensional boundary augmentation,

Tr exp(-t D_K^2) ~ [sum_e r_e ell_e/sqrt(pi)] t^-1/2

at small t, where each edge has r_e left/right profile pairs. Finite-dimensional boundary extensions and bounded mass/bridge perturbations do not change the leading one-dimensional Weyl coefficient. Combined with four-dimensional spacetime this is a five-dimensional ultraviolet carrier.

For example, on one massless interval with R=0 at both ends, lambda_n=n pi/L, n in Z, and the trace is exactly sum_n exp[-t(n pi/L)^2], with leading L/sqrt(pi t). This verifies the multiplicity and Weyl coefficient without an asymptotic fit.

The earlier metric-fibre reference has dimension 4+10=14. Its fhat7/fhat6/fhat5 weights therefore cannot be inserted into the graph trace merely by rescaling L. A derivation must supply the discarded transverse spectrum and the energy range in which the graph is an effective reduction. Equality of boundary response functions at low energy cannot determine that ultraviolet spectrum or its absolute gravitational coefficients.

## 6. What has been constructed

There is now an eigenvalue-independent augmented charged domain whose physical continuation gives the v2 matching signs, an explicit local Real doubling that reproduces the neutral mass pencil, and a common positive spectral interface with the gauge graph on fixed health strata. Their self-adjointness is a mathematical construction with supplied graph/kinetic/domain data. The [spectral-identification supplement](COMMON_GRAPH_SPECTRAL_IDENTIFICATION_2026-09-07.md) proves the complete charged cap-plus-characteristic correspondence at each fixed s>0; full neutral transport and the collapsed s=0 domain remain separate.

Still required for one complete physical theory are the metric-fibre-to-graph map, physical coefficient/scale selection, the global quotient/parity domain, a single interacting background-field gauge/fermion action and its quantum measure. The elementary parity/flavour model and any new axion module need explicit support and couplings in that theory. The exact trace benchmark in the companion note tests this spectral interface; it does not erase these requirements.
