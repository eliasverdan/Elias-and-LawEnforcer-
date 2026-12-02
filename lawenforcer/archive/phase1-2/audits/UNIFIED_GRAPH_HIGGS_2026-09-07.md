# One graph, a nonlinear Wilson Higgs, and a common-colour PQ interface

7 September 2026. Constructive successor, registered before computation. Earlier
Cards, engines, reports and manuscript are unchanged. The companion executable
checks algebraic identities and the actual loaded endpoint transcription; the
global arguments below are not inferred from sampled matrices.

**Result.** A single, explicitly chosen classical graph EFT accommodates the
actual lepton Card, complete quark/lepton gauge representations, the interacting
junction sigma model, a genuine Spin(5) Wilson Higgs and a relative PQ connection
on the same long edge. Its global Higgs coordinate is an S4 projector, with no
additional elementary Higgs. This resolves the earlier linear-Higgs coordinate
failure without using the enlarged SU(4) cap as a Spin(5) connection. Fixed
endpoint reductions impose a further topological restriction that no coordinate
change removes. The construction supplies the classical action and its local
domain; a physical fit, full graph running, ultraviolet completion and an
all-background quantum regulator/inflow construction remain separate work.

## 1. A definite global gauge graph

Use a closed oriented spin four-manifold X, a principal faithful SM bundle P,
and intervals I_s=[0,sL/4], I_l=[0,L], with 0<s<=1. Choose

G = [SU(3) x SU(2)_L x U(1)_(6Y)]/Z6,

G_s = [SU(4) x SU(2)_L x SU(2)_R]/Z2,

G_l = [SU(3) x Spin(5) x U(1)_(6X)]/Z6,

K = [SU(3) x SU(2)_L x SU(2)_R x U(1)_(6X)]/Z6.       (1)

The respective generators are (omega3,-I2,exp(i pi/3)),
(-I4,-I2,-I2), (omega3,-I4,exp(i pi/3)) and
(omega3,-I2,-I2,exp(i pi/3)). Here Spin(5)=Sp(2), with
Spin(4)=SU(2)_L x SU(2)_R in its two spinor blocks. On covering groups the maps are

K -> G_s: (g3,gL,gR,z) -> (diag(z g3,z^-3),gL,gR),
K -> G_l: (g3,gL,gR,z) -> (g3,diag(gL,gR),z),

G -> K: (g3,g2,z) -> (g3,g2,diag(z^3,z^-3),z).          (2)

The displayed central generators map to the generators being divided out.
Their kernels give precisely the indicated quotient, so these are faithful
embeddings, not just Lie-algebra embeddings. Extend P by (2) and pull back each
result to its interval. This fixes the chosen global category. It includes every
faithful SM bundle but does not sum independently over unrelated endpoint gauge
bundles. Smooth gauge connections are arbitrary within these induced bundles.

At the junction reduce both edge groups to K. The short six SU(4)/(SU(3)xU(1))
directions and long four Spin(5)/Spin(4) directions have geometric Dirichlet
gauge values. At the long far end reduce to K again; the short far group is G_s.
At the junction the sigma field has target (K_s x K_l)/G_diag and transforms by
left multiplication, with a right G redundancy. Its dimension is 30-12=18.
This is the faithful quotient version of the compact cover in
[INTERACTING_DOMAIN_RESIDUE](INTERACTING_DOMAIN_RESIDUE_2026-09-07.md).
The positive Ad(G)-invariant metric B descends through the central quotients.
The associated coset bundle has its reference section because both reductions
were induced from the same P. Integrate smooth sections in that chosen bundle;
do not assume every section has a global unitary-gauge representative.

The gauge action is exactly that note's supplied action:

S_g = sum_e alpha rho_e/(4L) integral_(X x I_e) F_e^a F_e^a
    + alpha/(2L^2) integral_X omega_mu^T B omega^mu,
omega=U^-1(d+A_b)U.                                    (3)

Use the actual invariant densities, including the SU(4) normalization of X,
and alpha=1 for the literal Card. The distinction between the EW array value
rho_X=8/3 at s=1 and an independently assigned U(1) coupling must be retained.
The bulk Card specifies a common SU(4) coefficient; it has not broken SU(4)
by separately choosing an X coefficient in its interior. Other alpha values
are new matching data. The full gauge dimension is 21+19=40, with 14 geometric
Dirichlet trace constraints and 18 boundary Goldstone coordinates. Thus the
constant-background complex remains precisely geometry's index-eight complex.

## 2. Complete fermions and allowed family coefficients

Let E denote the genuine G bundle (3,1,6Y=-2), F the Higgs representation
(1,2,6Y=3), and d=det F, with det E=d^-1. F denotes a representation bundle
here, **not an extra dynamical Higgs section**. Per family the all-left SM+NR
bundles are E tensor F, wedge2 E, E*, F*, d, 1. The physical long spinors are

W_l = (F tensor d^-1) direct_sum 1 direct_sum d^-1,
W_q = (E tensor d) tensor W_l
    = (E tensor F) direct_sum (E tensor d) direct_sum E.  (4)

They come respectively from (1,4,-3) and (3,4,1) of G_l. Their Z6 characters
are trivial: (-1)z^-3=1 and omega3(-1)z=1 on the generator. The first
doublet in W_l is canonically F*, using the SU(2) alternating tensor.
Short physical Dirac fields are Psi_L in (4,2,1) and Psi_R in (4,1,2).
The far left/right source choices give the familiar all-left
(4,2,1)+(bar4,1,2), the Spin(10) chiral 16 restricted to G_s. There are three
families. These are bulk graph fields; their retained modes are not added
again as separate boundary SM particles.

On every edge use the covariant five-dimensional Dirac action with Hermitian
family bulk masses, its symmetrized boundary kinetic action, and the actual
source-supported junction Dirac and sterile Majorana bilinears. Short bulk
and far coefficients are tied over the whole corresponding G_s representation.
Long bulk coefficients are tied over the whole Spin(5) spinor; long far
coefficients distinguish its two Spin(4) summands but stay tied within each.
These ties are satisfied by extending the loaded lepton coefficients identically
to their missing quark and charged/neutral partners. This is an explicit
extension of a slice, not a measured prediction for the omitted sector.

At the junction, G invariance allows independent family matrices for the
Q, u, d, L, e, N supports. Dirac bridges join identical G representations
on opposite source chiralities. Majorana terms only use the sterile N supports.
In particular no free active LL Majorana term or doublet-singlet mass is inserted.
The Higgs dependence comes from the connection and its endpoint transport.

For a concrete unfitted quark choice, retain the lepton short/far/bulk matrices,
take the high/long Q kinetic and bridge matrices from their lepton-doublet
counterparts, and the u,d kinetic matrices from the charged-singlet counterparts.
Choose the two high/long singlet bridges (in the same dimensionless units) as

lambda_u=.05 diag(1,2,3),
lambda_d=.02 [[3,1,i],[1,4,1],[-i,1,5]].                   (5)

Both are positive Hermitian and invertible. With A=diag(1,2,3) and the second
unscaled matrix B, Im tr([A,B]^3) is nonzero. There is consequently no forced
reality of the supplied flavour spurions. This is not a calculation of CKM
parameters of the full graph; that requires its light-mode matching. Rescaling
either matrix gives a second admissible model. Thus the gauge/domain completion
still does not derive unique flavour coefficients.

For the enlarged junction symmetry, write each old G-invariant Hermitian
block as A(U,c)=rho(U) A_*(c) rho(U)^dagger; use
M(U,c)=rho(U)^(-T) M_*(c) rho(U)^(-1) for a symmetric Majorana contraction.
They are independent of U->Uh precisely because A_* and M_* are G intertwiners.
All short/long boundary fields in (4) are genuine representations of K_s x K_l,
so this construction is globally meaningful. It supplies Goldstone vertices
that would be missing if the numerical unitary-gauge matrices were kept fixed.
Use a covariant symmetrized kinetic bilinear when U or the family coefficients
vary. A derivative of K or of a source frame is then an interaction, not zero.

Promote just these allowed family blocks to SM-singlet fields c, K=exp H on
positive kinetic supports, and use the canonical Frobenius kinetic metric and
finite orbit selector of [COUPLED_ACTION_REDUCTION](COUPLED_ACTION_REDUCTION_2026-09-07.md),
section 3, around the stated lepton Card and choice (5). Shared blocks are one
field. The family scalar scales M_F,m_C and its target are supplied. No new
gauge-charged elementary Higgs has entered.

## 3. A genuine Spin(5) global Higgs coordinate

The compact homogeneous space Spin(5)/Spin(4) is S4. In a local Spin(4) frame
write n=(h,n5), n5^2+h^dagger h=1, with h a dimensionless section of F. Put

epsilon=[[0,1],[-1,0]], J_h=(epsilon bar h, h),
H(n)=[[n5 I2,J_h],[J_h^dagger,-n5 I2]],
P(n)=(I4+H(n))/2.                                       (6)

Under SU(2)_L x U(1)_Y this is the equivariant map between the two summands
of W_l in (4). More generally it is the Clifford multiplication map in the
Spin(5) spinor. J_h^dagger J_h=|h|^2 I2 and H(n)^2=I4, so P is a smooth
Hermitian rank-two projector on all of S4, including h=0,n5=+1 and h=0,n5=-1.
In a fixed local spinor frame choose

Gamma_i=[[0,i sigma_i],[-i sigma_i,0]] (i=1,2,3),
Gamma_4=[[0,I2],[I2,0]], Gamma_5=diag(I2,-I2).

The generators [Gamma_a,Gamma_b]/4 preserve Omega=diag(epsilon,epsilon),
the physical quaternionic form in this local frame. Globally on W_l the pairing
is d^-1-valued: wedge2(F tensor d^-1)=d^-1 and the pairing of 1 with d^-1 has
that same value. The full representation satisfies R^T Omega R=z^-6 Omega
under its U(1)_(6Y) action. Thus this is the twisted Spin(5) x U(1) quotient
spinor structure, not a separately defined untwisted Spin(5) spinor bundle on
every faithful bundle. No square root of d is chosen. Its scalar-twist factors
cancel in End(W_l), where P and the transported involution are defined; quark
transport tensors the same endomorphism with E tensor d. The local Spin(5)
connection and its transition law remain those of (1). This construction does
not use the diagonal iI2,-iI2 generator which failed the
symplectic test in the earlier linear-h completion. The change of basis from
that note changes Omega as well; comparing forms in different frames without
conjugating them would be an erroneous obstruction.

For the Card ray h=(0,sin theta), n5=cos theta, define

W_theta=[[cos(theta/2) I2,sin(theta/2) I2],
         [-sin(theta/2) I2,cos(theta/2) I2]].

Then P(n)=W_theta^dagger P0 W_theta, P0=diag(I2,0), and
W_(theta+2pi)=-W_theta while P_(theta+2pi)=P_theta. This is exactly the spinor
rotation used by the old far polarization, extended to both charged and
neutral internal pairs. Its adjoint rotation has angle theta, not theta/2.
The standard use of an SO(5)/SO(4) Wilson phase as a Higgs coordinate is described
by [Hosotani and Sakamura](https://arxiv.org/abs/hep-ph/0703212). Equations
(6)-(8) are the direct global-domain construction for the present graph.

The fundamental Higgs variable in this action is the long connection A5,
together with the existing endpoint reductions and junction sigma. Its parallel
transport W defines the relative far reduction. The n in (6) is that derived
reduction in a gauge where A5 is removed. Do not integrate both an independent
h field and A5. In a varying background, the same transformation induces an
A_mu connection and differentiated source-frame terms. Dropping them would
match the constant Card but change the interacting theory.

## 4. The actual positive endpoint domain in projector form

At an outward-positive far endpoint the physical profile polarization is

x=P L+(1-P) R,
y=P R-(1-P) L,
Pi(P)=[[P,1-P],[-(1-P),P]].                               (7)

It is unitary and preserves the canonical Green matrix [[0,-I],[I,0]]. At
outward-negative junctions use the corresponding outward signs as in the
common graph operator. In the full Lorentz field x means
(S_L tensor Ran P) direct_sum (S_R tensor Ran(1-P)); it does not add a left
Weyl spinor to a right Weyl spinor without their source-space identification.
The source chirality is 2P-1 and the complementary chirality its negative.

Let Z_d,Z_s be the actual positive far family matrices. The transported metric is

K_F=P tensor Z_d+(1-P) tensor Z_s.                        (8)

It is positive even at the poles, with smallest eigenvalue the minimum of those
of Z_d and Z_s. In fixed internal/family order, with the same W on L and R,

Pi(P)=diag(W^dagger,W^dagger) Pi(P0) diag(W,W),
K_F=W^dagger K_F,0 W.

Thus multiplying both x and y by W gives the actual Card far rows
Pi(P0) diag(W,W). Their equation y-zK_F x=0 and their boundary norm agree
exactly. The checker tests the full three-family raw polarization, not only its
determinant or zeros. Restoring L makes K_F a kinetic length and B a
dimensionless boundary mass; bulk masses have dimension L^-1.

On each fixed smooth background the augmented Hilbert space includes every
positive boundary state (v=x) with metric K. The operator is

D(psi,v)=(D_y psi,K^-1(Bx+y)), Dom D={psi edgewise H1,v=x}.

The boundary Green form cancels the bulk form. Surjectivity of the full source
and complementary traces and the adjoint argument give self-adjointness and
compact resolvent for positive edge lengths, just as in
[COMMON_GRAPH_OPERATOR_DOMAIN](COMMON_GRAPH_OPERATOR_DOMAIN_2026-09-07.md).
This proof is frame-covariant. Smooth base dependence gives vector bundles of
these domains; it is not a proof of strong ellipticity of every coupled Hessian.
Majorana terms use the complete conjugate bundle on the hole carrier, the
antisymmetric spin tensor, and the all-left transformations in
[NEUTRAL_DOMAIN_COMPLETION](NEUTRAL_DOMAIN_COMPLETION_2026-09-07.md).
Their full-cap identification and spin/Pfaffian factors hold on the Card ray;
there is no independent neutral projection on arbitrary backgrounds.

## 5. The topological restriction that S4 does not remove

A smooth connection gives a bundle isomorphism by parallel transport. Therefore
P(n)=W^dagger P0 W implies Ran P(n) is isomorphic to Ran P0. Pointwise projector
existence does not prove the existence of such a W. The canonical quaternionic
line over S4 is the elementary counterexample. For P(n) in a trivial C4 bundle,
the Grassmann connection has curvature P(dP)^2 P. The Clifford trace yields

integral_S4 tr[P(dP)^4]=+/-8 pi^2,
c2(Ran P)=+/-1.                                         (9)

The sign is an orientation convention; its nonzero value is enough. To see the
normalization without a grid, tr Gamma_a Gamma_b Gamma_c Gamma_d Gamma_e
=+/-4 epsilon_abcde and integral epsilon n dn dn dn dn=64 pi^2. This is the
quaternionic Hopf bundle/instanton underlying the
[second Hopf construction](https://arxiv.org/abs/hep-th/0201016).
A global W relating this P to a constant projector would trivialize that bundle,
contradicting (9). There is no global coset representative on the whole sphere.

There is also a counterexample inside the chosen faithful SM category. Take
X=S4, E trivial, d trivial and a weak F with c2(F)=1. Equation (4) gives
W_l=F* direct_sum 1 direct_sum 1. At the north pole Ran P=F*, while at the south
pole Ran P=1 direct_sum 1. Both projectors exist globally; they are not related
by a bundle automorphism because their second Chern numbers differ. Therefore
a global constant-theta trajectory from north to south cannot exist on this
bundle with the fixed endpoint reductions. No smooth nonvanishing Higgs
direction needed for that path exists there either.

Our definite choice is to keep the endpoint reduction topology fixed and
integrate the actual gauge connection and existing sigma fields. Only their
transport-compatible n occur. All faithful SM bundles are allowed, and the
reference A5=0 sector exists on each. Higgs zeros and antipodes are regular
pointwise and can occur locally; an arbitrary global S4 map is not automatically
an allowed Wilson configuration. Allowing additional topological endpoint
reductions would change this model's configuration space. It is not silently
included. A compact coordinate solves the coordinate problem, but the stronger
claim that every nonlinear Higgs section is one original Wilson connection is
false under unchanged endpoint data.

## 6. One Higgs normalization and one chosen vacuum functional

For A5=theta(x)T/L with the actual constant ray generator, (3) gives

S_theta=1/2 integral f_theta^2 (partial theta)^2,
f_theta^2=alpha rho_l ||T||_gauge^2/L^2.                 (10)

The invariant gauge norm must be the one used in F^aF^a. The spinor matrix norm
-tr T^2=1 for the generator above is not automatically the component norm of
the separately normalized adjoint Card. Equation (10) keeps that conversion
explicit. There is no second independent Higgs kinetic term.

A definite supplied four-dimensional Wilson EFT selector is

w=1/4 tr[H_F W H_J W^dagger],
V_sel= kappa L^-4 (w-w_*)^2, kappa>0, -1<w_*<1.          (11)

H_J,H_F are the fixed reduction involutions in their respective fibres. Their
transported contraction is globally gauge invariant and equals cos theta on
the Card ray. It exists on all the allowed bundles even where no neutral frame
exists. This term is nonlocal along the interval; it is supplied matching data
in a Wilson EFT, not an allowed local five-dimensional A5 mass counterterm.
It cannot be added while claiming that the old finite Wilson determinant alone
selected the vacuum. Its tree ray curvature is
2 kappa L^-4 sin^2 theta_*; this is positive for the displayed range.

The finite one-loop graph potential and new scalar/PQ loops shift this minimum.
At a chosen nonenhanced reference one may specify a polynomial in w with
independently prescribed value, first derivative and second derivative to match
the full potential and desired positive curvature. Since dw/dtheta is nonzero
there, that three-jet map is invertible. This is a concrete finite matching
prescription, not radiative protection or a predicted mass. The full matched
potential must be stationary in theta, the coefficient fields, PQ phase and
radius together. Root's radion action and transverse module must use this same
total potential, not the isolated minimum of (11).

Fixed scales/data are L, s, kappa,w_*, M_F,m_C, the Card and quark target,
the common matching scale mu_*, gravitational finite terms, and the PQ data
below. A transverse Bott module, if supplied by the root construction, tensors
every bulk and boundary state with the same exterior-form space. Its form
grading preserves this domain when coefficients are transverse-independent;
the physical trace includes its ordinary heat multiplicity. No supertrace is
substituted for the fermion trace.

## 7. PQ on the existing long interval, with the same colour bundle

Add a relative compact U(1)_PQ connection B on I_l, not a second SM interval.
Fix boundary trivializations, allow gauge transformations equal to one at both
ends, and use B_mu=0 there. A gauge-fixed Neumann condition on B5 gives the
constant mode t=integral B5 dy, with t~t+2pi. The genuine G_l bundle
E_l=(3,1,6X=-2) restricts to E, and

C3=c1(E_l)^2-3c2(E_l)=3 Q3,
S_E,PQ=1/(4g5,P^2) integral F_B^2 - i integral B wedge C3. (12)

The topological factor is exp(i integral B wedge C3); the displayed -i is
its Euclidean-action convention. The expression means its differential-character
extension on nontrivial bundles. Integral periods of C3 make that factor invariant under the allowed
large relative gauge transformations. With Q3 normalized as the ordinary colour
instanton number in a liftable pure-colour sector, the low-energy angle is
Theta_matched+3t and f_a=1/(3 sqrt(g5,P^2 L)). This keeps the physical axion
normalization distinct from that of the Wilson coordinate itself.

Because a bundle over X x I_l is a pullback up to isomorphism, the C3 slice
class is constant. There are no independently chosen colour bundles on different
slices of this continuum model. The junction sigma links the two induced colour
reductions. The short SU(4) interior still has its own invariant topological
characters: E3 is not a covariantly preserved subbundle of an arbitrary SU(4)
connection there. Its heavy thresholds and finite theta matching therefore must
be included in Theta_matched; (12) is not a claim that a pure-colour C3 form
extends as an SU(4)-invariant pure-colour form through the whole short edge.

For a definite allowed PQ-breaking sector put one uncoloured charge-one complex
scalar Q on this same I_l, with mass m>0, action |D_B Q|^2+m^2|Q|^2 and
endpoint sources J0 Q(0)+JL Q(L)+h.c. The scalar is new; it is not the Higgs.
Their tree exchange has the explicit amplitude
2|J0 JL|/[m sinh(mL)] multiplying cos(t+delta). Weak flavour phases need not
align delta. The relative-gauge construction protects local shift-violating
operators in the interior but does not remove these endpoint-to-endpoint
effects. Quality requires their matched slope, and every other allowed source,
small compared with 3 epsilon chi_QCD.

[PQ_UV_COMPLETION](PQ_UV_COMPLETION_2026-09-07.md) supplies an exact finite
Gaussian chain/transfer bound on the same long interval and this scalar sector.
It is an interface for a regulator or UV proposal, not a proof of the full
interacting graph's ultraviolet completion. Radial link zeros in a product
colour parent would reopen independent-site bundle sectors; the continuum slice
argument must not be reused after making that change.

This unified spectrum contains the actual short leptoquarks, long Spin(5)
vectors, three families of complete bulk quark and lepton spinors, junction
Goldstones and coefficient scalars. Consequently the numerical pure-Yang-Mills
tower window in [PQ_PHYSICAL_WINDOW](PQ_PHYSICAL_WINDOW_2026-09-07.md) does
not carry over. Gauge running, the boundary sigma cutoff and axion quality must
be rematched with this spectrum before selecting a physical numerical point.

## 8. The exact scope of the quantum and physical claim

Every classical term above is globally gauge covariant in the chosen category;
all fermion representations descend through the specified quotients, and the
actual constant-background positive domain is retained. The endpoint anomaly
test uses the full parent boundary groups, not only the low-energy SM group.
At the short far endpoint the all-left representation is
(4,2,1)+(bar4,1,2): its SU(4) cubic coefficient is 2-2=0, and each SU(2)
has four doublets per family. At a long K endpoint its physical chiral content is

left: (3,2,1)_1 + (1,2,1)_-3,
right: (3,1,2)_1 + (1,1,2)_-3.                          (13)

Writing right fields as conjugate left fields gives the exact coefficients

| Anomaly coefficient | Value per family |
|---|---:|
| SU(3)^3 | 2-2=0 |
| X SU(3)^2 | 2-2=0 |
| X SU(2)_L^2 | 3-3=0 |
| X SU(2)_R^2 | -3+3=0 |
| X^3 | (6-54)-(6-54)=0 |
| X-gravity | (6-6)-(6-6)=0 |
| SU(2)_L, SU(2)_R doublet counts | 4, 4 |

The long junction reverses the complete source chiralities and hence reverses
these zero coefficients. The short junction has the same complete PS pack as
its far end, restricted to K when required. Possible conventional one-half
weights of endpoint-localized five-dimensional anomalies do not change their
vanishing. The augmented kinetic coordinates v=x are traces of these fields,
not independent four-dimensional species to count a second time. Positive
kinetic deformations do not change this representation anomaly class.

These full endpoint chiral representations are complete restrictions of
Spin(10) 16s, or their opposite chirality. The Spin(10) extension also supplies
the faithful-quotient four-dimensional global anomaly argument; even doublet
counts alone would not prove a quotient-bundle theorem. For the retained SM
module, the all-faithful
spin-bundle anomaly-line extension is the one already proved in
[GLOBAL_PHASE_EXTENSION](GLOBAL_PHASE_EXTENSION_2026-09-07.md), using
[Garcia-Etxebarria and Montero](https://arxiv.org/abs/1808.00009) and
[Davighi, Gripaios and Lohitsiri](https://arxiv.org/abs/1910.11277).

This does not by itself select a global eta/Pfaffian orientation for the complete
five-dimensional graph theory under all endpoint gauge transformations and
sigma-field topology. A gauge-invariant regulator, the allowed bulk parity-odd
terms/inflow and their faithful-bundle quantization must be supplied together.
Four-dimensional anomaly cancellation is a necessary consistency result, not
that full construction. It also leaves the four finite spin-SM topological
characters found in the global-phase note. The PQ Ward identity controls the
matched QCD-relative combination in (12), subject to explicit breaking and
heavy matching; it does not set every topological angle to zero.

The concrete advances are one faithful graph gauge group, complete boundary
representations, a genuine Spin(5) Higgs projector, the exact Card source/norm
map, explicit family/sigma couplings, and a common-colour PQ action with no
duplicated Higgs or light SM fields. The forced restrictions are equally
concrete: fixed-topology transport-compatible Higgs sectors, new quark/flavour
and finite-potential input, a rematched physical spectrum and a still-required
global quantum regulator/UV construction. No full phenomenological or quantum
completion is certified by the finite checker.

## 9. The completed bulk spectrum changes the one-loop KK coefficients

There is a useful matching result before calculating individual mass thresholds.
Define the signed four-dimensional coefficient by

d(g^-2)/d log mu = b/(8 pi^2),
b_KK = (7/2) C_A - (4/3) sum_(bulk Dirac) T(R).           (14)

Positive b means antiscreening. At one complete interval KK level the gauge
coefficient is (11/3-1/6)C_A=7C_A/2: a background-gauge vector/ghost system
together with the one real adjoint A5 component. The eaten Goldstone and ghosts
are already accounted for; an extra scalar Higgs tower must not be added. Each
five-dimensional complex Dirac multiplet supplies one four-dimensional Dirac
multiplet per asymptotic positive-mass interval level. Counting both signed
eigenvalues of D_G as two Dirac particles would double its screening contribution.
These are the ordinary background gauge-kinetic terms; compare the gauge,
extra-component, ghost and Dirac separation in
[Pastor-Gutierrez and Yamada, equations (28), (33)-(34)](https://arxiv.org/html/2401.07908v2).
Their circle sums and flow convention are not substituted for the interval
measure or the convention (14).

Normalize the fundamental SU(n) index and Spin(5) spinor index to 1/2.
C_A(SU3)=3, C_A(Spin5)=3, C_A(SU4)=4 and C_A(SU2)=2. The three complete
long families (3,4)_1+(1,4)_-3 give

sum T_SU3 = 3[4(1/2)]=6,
sum T_Spin5 = 3[(3+1)(1/2)]=6,
sum X^2 = 3[12(1/6)^2+4(-3/6)^2]=4.                    (15)

The three short families (4,2,1)+(4,1,2) give sum T=6 for SU4, SU2L and
SU2R separately. Consequently the parent coefficients are

| Edge | Parent gauge factor | Gauge contribution | Dirac contribution | b_KK |
|---|---|---:|---:|---:|
| Long | SU(3) | 21/2 | -8 | 5/2 |
| Long | Spin(5) | 21/2 | -8 | 5/2 |
| Long | X=q/6 | 0 | -16/3 | -16/3 |
| Short | SU(4) | 14 | -8 | 6 |
| Short | SU(2)_L | 7 | -8 | -1 |
| Short | SU(2)_R | 7 | -8 | -1 |

Projection onto the common generators must include heavy parent gauge bosons.
The Spin(5) SU2L and SU2R embeddings have index one, so each projected long
coefficient remains 5/2. It is incorrect to replace the long gauge term by
7 C_A(SU2)/2 while retaining Spin(5) matter: that would omit the coset vectors.
Likewise the short colour coefficient is 6, including its SU4 leptoquarks.
With tr_fund(t15^2)=1/2,

X=diag(1,1,1,-3)/6=sqrt(2/3)t15,
Y=T_R3+X.

The short X kinetic coefficient is therefore (2/3)b_SU4=4, and the short Y
coefficient is b_SU2R+b_X=3. Long Y has b_Spin5+b_X=-17/6. Bulk mixed
TR3-X traces vanish by tracelessness of TR3 on each full multiplet; a boundary
mixed counterterm is separate data. The projected table is

| Common generator | Long b_KK | Short b_KK |
|---|---:|---:|
| SU(3)_c | 5/2 | 6 |
| SU(2)_L | 5/2 | -1 |
| Y, in physical SM normalization | -17/6 | 3 |

A direct independent charge check gives sum Y^2=10 for either complete edge
spectrum. The long gauge projection is 21/2, giving 21/2-40/3=-17/6; the short
gauge projection is 7+(2/3)14=49/3, giving 49/3-40/3=3. These are physical Y
coefficients; a GUT-normalized coupling would require the corresponding rescale.

At each fixed s>0, finite-rank endpoint augmentation, Robin couplings, bounded
bulk masses and Wilson transport leave the bulk interval Weyl density
N_e(mu)=ell_e mu/pi+O(1) unchanged. For the leading common-diagonal bulk term,
the specified four-dimensional logarithmic threshold-sum prescription therefore
combines the coefficients as

8 pi^2 d(g_a^-2)/d log mu |_bulk,Weyl
 = (mu L/pi)[b_(a,l)+(s/4)b_(a,s)] + O(1),

b_c,Weyl = 5/2+3s/2,
b_L,Weyl = 5/2-s/4,
b_Y,Weyl = -17/6+3s/4.                                  (16)

At s=1 these dimensionless brackets are respectively 4, 9/4 and -25/12.
The short weak tower screens although the combined bulk weak bracket remains
positive for 0<s<=1; the combined hypercharge bracket is negative throughout.
The complete long colour matter reduces its pure-gauge coefficient from 21/2
to 5/2, and short colour from 14 to 6. This materially changes the earlier
pure-gauge PQ running estimate.

Equations (14)-(16) mean the high-level bulk contribution in the stated
four-dimensional logarithmic matching convention. They do not define a
regulator-independent power-law running of a nonrenormalizable five-dimensional
theory: the finite local bulk kinetic matching remains input. They also are
not a threshold curve for the Card. Actual masses, normalized vertices,
symmetry-breaking thresholds, finite junction/Goldstone effects, and boundary
counterterms must be matched before evolving a measured coupling. In
particular the coefficient scalars are gauge singlets, the eighteen boundary
Goldstone coordinates have no independent bulk KK tower, and the uncoloured PQ
messenger has no SU3/SU2/Y index. Their other interactions are not declared zero.

The intended window is above the bulk masses and many KK levels of both edges,
but below the boundary EFT cutoff and any additional transverse excitations.
If the Bott module is attached, mu must be below its first gap sqrt(2)/epsilon
in physical mass units. Above that threshold its ordinary fermion multiplicity
changes this table, as do the nine transverse gauge components of the weighted
de Rham boson completion. Their zero-form and one-form transverse traces are
K_N0 and 9 exp(-2u) K_N0 respectively, not the Bott fermion supertrace. The s->0
limit at fixed energy need not contain even one
short excited level, so exchanging that limit with the high-energy Weyl limit
would be invalid. No evenly spaced tower is used here as an actual Card spectrum.
