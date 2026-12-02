# Resolved local geometry: common measure, exact matching and gauge determinant

9 September 2026. Independent analytic supplement to the [common-origin construction](COMMON_ORIGIN_WILSON_2026-09-09_CONSTRUCTION.md) and [fermion transfer proof](COMMON_ORIGIN_WILSON_2026-09-09_FERMIONS.md). This note specifies the local quadratic action and its domain, derives the responses of a finite collar and connector, and independently checks the full common-trace gauge determinant. It performs no vacuum scan and changes no earlier model.

**Result.** A specified finite piece of shared geometry does correlate the gauge and fermion response operators, including their higher derivatives and determinant caps. A freely shared scalar measure alone does not fix a physical relation between gauge contrast and canonical fermion propagation: that measure cancels from the symmetrized Dirac action. The minimally resolved parent removes independent seam parameters by transparent propagation. Its complete gauge contribution still favors the two enhanced endpoints, for every regular positive common density profile. Together with the independently derived transparent-fermion sign, this parent selects the pi endpoint and supplies no generic broken Wilson vacuum.

## 1. A concrete local common-measure action and its limitation

Use one globally oriented compact interval I=[0,T], with H=(SU(4) x Spin(5))/diag Z2 and R=(4,4), and a fixed positive smooth scalar w(y). For clarity initially take flat five-dimensional metric. An actual local common-measure action is

    S = integral d4x dy w(y) {
          -1/(4g5^2) <F_MN,F^MN>_H
          +(i/2)[bar(Psi) Gamma^M D_M Psi
                         -(D_M bar(Psi)) Gamma^M Psi]
          -M(y) bar(Psi) Psi },                            (1)

where M is real and proportional to the identity in R and in the selected common family space. The inherited common trace is <X,Y>_H=(1/2)tr_R(XY) for Hermitian generators; its restrictions are the previously used 2tr_4 forms on both simple ideals. Its relative normalization is a selected parent action principle, not a consequence of the product group alone. The overall dimensional gauge normalization g5 remains an input.

The canonical change of variables

    chi=sqrt(w) Psi                                        (2)

removes w exactly from the entire symmetrized Dirac term, including its gauge vertices, and from w M bar(Psi)Psi. Indeed the two contributions containing (partial_M log w)/2 cancel in the left-right derivative. The positive fermion time norm becomes integral chi-dagger chi. Before this change the Euler expression contains the normal connection term (partial_y log w)/2; this is not an independent scalar mass and is removed by (2).

The gauge kinetic density remains rho=w/g5^2. Rescaling a connection by sqrt(w) is not an invariant canonical analogue of (2): it changes its inhomogeneous gauge transformation and interactions. Thus different positive w profiles can give different gauge reflection with exactly the same canonical fermion transfer at fixed M,T. Bare coefficients expressed in the noncanonical Psi trace can conceal this distinction.

This is a precise obstruction to claiming that a common overall measure, by itself, derives correlated gauge contrast and physical fermion boundary operators. It does not deny the exact relations supplied by a *specified finite collar* below. Length, mass, endpoint conditions and the full action are essential to those relations.

## 2. Domain of the resolved parent

The actual short far endpoint reduces H to G_s, and the actual long far endpoint reduces H to G. Artificial internal cuts do not impose a subgroup reduction. Work first in a gauge retaining the actual connection; placing Wilson transport in the long endpoint projector is an equivalent fixed-background description.

In canonical variables the first-order profile expression is

    D_int = [[0,-D_y-M],[D_y-M,0]],
    D_y=partial_y+A_y.                                    (3)

For the two chiral components chi=(L,R), its exact Green form, with inner products antilinear in the first argument, is

    <chi,D_int eta>-<D_int chi,eta>
       = [R_chi^dagger L_eta-L_chi^dagger R_eta]_0^T.        (4)

At each physical endpoint retain the mixed old far chirality condition

    P_- L=0,             P_+ R=0,                         (5)

with the appropriate physical internal projector at that endpoint. The source traces P_+L and P_-R are unrestricted. Each endpoint subspace is isotropic for (4), has half the full trace dimension, and is maximal isotropic. For bounded real M and smooth background connection on a compact interval, the H1 domain with (5) therefore defines a self-adjoint Dirac operator with compact resolvent. This is an ordinary bulk Hilbert space realization. There are no independent zero-norm boundary coordinates or an inverse of a vanished boundary kinetic matrix.

At an artificial cut the canonical spinor is continuous. In a piecewise smooth common-measure limit this means

    sqrt(w_left) Psi_left = sqrt(w_right) Psi_right.       (6)

The Green currents then cancel across the cut. Imposing continuity of bare Psi across a finite discontinuity of w instead would require an additional interface prescription and would not follow from the smooth common-measure action. Fixed spin-frame phases must be included when translating one global orientation into the old two outward edge coordinates. The transparent zero-length connector corresponds there to zero seam kinetic lengths and a unit-modulus bridge, up to that fixed phase; it leaves no freely selectable lambda.

For a common positive gauge density rho, a tangential fluctuation has the closed quadratic form

    q_p[A] = integral_0^T rho(y)(|D_y A|^2+p^2|A|^2)dy,    (7)

with A(0) in g_s and A(T) in the transported g. The natural rows are the projections of the outward flux epsilon rho D_y A onto those allowed algebras equal to zero. At an artificial cut A is continuous and rho D_y A is continuous in the global orientation. This is the positive self-adjoint Sturm realization; the conditions remain meaningful for positive piecewise smooth rho. No physical sigma is needed at an artificial cut.

The three ordinary complex family copies and the 16 internal Dirac components per family are retained. At aligned endpoint projectors the canonical zero solutions are L=exp(integral M)u_+ and R=exp(-integral M)v_-, giving eight left and eight right zero modes per family. Finite resolved propagation redistributes their norm; it does not create a separate boundary family.

## 3. A finite endpoint collar fixes a complete response

Take a collar of length delta>0, constant rho>0, canonical massless Dirac field, and no microscopic endpoint kinetic action. At its *physical far end* let P be the allowed gauge algebra. The entrance has full H values. Eliminating the physical far trace gives the exact entrance gauge Dirichlet-to-Neumann operator

    N_G(p) = rho p [tanh(p delta) P
                                +coth(p delta)(1-P)].     (8)

The transported P and any parallel transport are those of this same collar. On its allowed channels this is p^2 K_G(p), where

    K_G(p)=rho tanh(p delta)/p.                            (9)

The canonical fermion source response in a channel with the same source chirality at entrance and far end is -i tanh(p delta). In the corresponding boundary kinetic notation,

    K_F(p)=tanh(p delta)/p,
    K_G(p)=rho K_F(p).                                    (10)

These equalities are exact for this specified constant collar. They give

    K_F=delta-(delta^3/3)p^2+(2delta^5/15)p^4+... .          (11)

The opposite-chirality fermion response contains coth(p delta); it is not replaced by the same local kinetic length. The forbidden gauge channels have finite admittance

    rho p coth(p delta)
       =rho/delta+(rho delta/3)p^2
                              -(rho delta^3/45)p^4+... .  (12)

Keeping a hard Dirichlet projector at the artificial entrance would replace (12) by a different theory. All entrance channels, all response terms and the determinants of the eliminated collar problem are required. Poles of an individual reduced response are not extra physical modes when its corresponding cap cancels them in the full characteristic.

The thin-layer limit illustrates the limitation in section 1. If delta tends to zero while rho delta=gamma>0 is held fixed, the allowed gauge kinetic coefficient tends to gamma, whereas the canonical fermion coefficient tends to zero. The field inside a region of large common weight has the compensating canonical normalization (2). Naively counting integral w as a physical fermion kinetic length misses that normalization and the actual first-order matching.

Thus a constant finite collar supplies the relation (10), but a freely adjustable density is still an independent physical input; the common measure does not derive its value. A derivative truncation of (11) requires p delta much smaller than one. A full one-loop Wilson integral has no such restriction at every momentum, so the full functions and caps are used before drawing a vacuum conclusion.

## 4. A finite central connector derives the bridge and both kinetic responses

Let a massless connector occupy [0,d], d>0, in the global coordinate. At spectral value z=ip its canonical transfer is

    [L(d),R(d)]^T = [[c,i s],[-i s,c]][L(0),R(0)]^T,
    c=cosh(pd),     s=sinh(pd).                            (13)

Select connector sources x=(L(0),R(d)) and complementary traces y=(-R(0),-L(d)). These source signs give the same canonical Green pairing as (4). Direct elimination yields

    y = -[i tanh(pd) I_2 + sech(pd) sigma_1] x.             (14)

On attachment to the two exterior pieces the complementary outward traces have opposite signs. Consequently their effective equation can be written y_ext+B_eff x=ip K_eff x, with

    K_eff(p)=[tanh(pd)/p] I_2,
    B_eff(p)=-sech(pd) sigma_1.                            (15)

An allowed fixed phase on one endpoint spin frame changes the displayed bridge sign without changing its magnitude. Equations (14)-(15) prove

    k_Js(p)=k_Jl(p)=tanh(pd)/p,
    |lambda(p)|=sech(pd),
    [p k_J(p)]^2+|lambda(p)|^2=1.                          (16)

The actual fixed domain is the resolved bulk domain in section 2. The energy-dependent matrices (15) are its exact reduced response, not a new independent local boundary domain. Per rotating internal pair the eliminated connector cap contributes cosh^2(pd). Restoring this cap and the side caps gives the full massless pair characteristic

    D_full(p,x)=sinh^2[p(L_s+L_l+d)]+x,
    x=sin^2(theta/2),                                     (17)

up to a common angle-independent normalization. The explicit matching is also given in the [fermion note](COMMON_ORIGIN_WILSON_2026-09-09_FERMIONS.md).

The *same connector* has the two-entrance gauge kernel

    N_G,J(p)=rho p [[coth(pd),-csch(pd)],
                              [-csch(pd),coth(pd)]].      (18)

Its low-momentum expansion is

    (rho/d)[[1,-1],[-1,1]]
      +(rho d p^2/6)[[2,1],[1,2]]+O(rho d^3 p^4).          (19)

Thus a finite connector supplies relative-connection stiffness and a correlated matrix of diagonal and cross kinetic terms. Both entrance connection values exist. In separate endpoint gauge frames the cross term is dressed by the connector's parallel transport. That transport is the Wilson field of the retained or eliminated gauge segment; it is not an extra sigma to count again.

At fixed rho,M, the limit d to zero sends the gauge relative stiffness to infinity and recovers the hard connection weld; simultaneously K_eff tends to zero and |lambda| tends to one. Imposing a hard gauge weld at a finite d while retaining (16) only in the fermion sector fails to represent the shared connector action.

A real constant connector mass gives a useful further exact example. Put

    omega=sqrt(p^2+M^2),
    D=cosh(omega d)-(M/omega)sinh(omega d)>0,
    t=(p/omega)sinh(omega d).

The same source calculation gives

    K_eff(p)=t/(pD) I_2,       B_eff(p)=-(1/D) sigma_1.     (20)

At zero momentum,

    |lambda(0)|=exp(Md),
    K_eff(0)=[exp(2Md)-1]/(2M),                            (21)

with the continuous M=0 limit d. This derives a nonunit bridge from a specified local mass and length, together with its kinetic response and complete momentum dependence. It does not reintroduce an arbitrary independent bridge. No vacuum result here assumes that the massless identity (16) holds for (20).

## 5. A genuine metric origin is stronger than a freely shared measure

For the actual conformal metric

    ds^2=a(z)^2(eta_mu_nu dx^mu dx^nu+dz^2), a>0,

minimal Yang--Mills and covariant Dirac actions give

    rho(z)=a(z)/g5^2,
    chi=a(z)^2 Psi,
    S_F=integral d4x dz bar(chi)[i slash(D)_flat-a(z)m(z)]chi.
                                                               (22)

The spin connection and conformal Dirac weights give this result; it is not obtained by multiplying every flat kinetic term by sqrt(-g) alone. Equivalently in proper normal distance dy=a dz the gauge derivative and four-momentum coefficients are a^2 and 1, while the canonically rescaled Dirac four-dimensional derivative has coefficient a^-1. Conformal coordinates turn that propagation speed into the interval length and give (22).

This is a concrete common physical origin. It fixes canonical mass M=a m and the gauge density from the same metric, and an artificial cut has no independent microscopic boundary action. In the massless case canonical fermions still see the conformal interval length rather than an arbitrary extra reflection coefficient from a. Smooth warp variations therefore need not change the fermion transfer even though they change the gauge DtN map.

The metric and its stabilization have not been derived from Einstein or scalar field equations here. A freely chosen function a(z) remains functional input. Nor does minimality at the *physical* endpoints follow from symmetry alone: additional endpoint operators are allowed unless a microscopic principle fixes them. The transparent parent is a definite restriction of those operators, not a proof that an interacting quantum completion cannot generate boundary terms.

## 6. Independent gauge determinant for every positive common profile

This derivation permits the more general positive scalar Sturm form

    q_p[A]=integral [P(y)|A'|^2+p^2 Q(y)|A|^2]dy,
    P,Q>0,                                                (23)

common to all 25 H generators. The parent in (22) has P=Q=rho. Smooth positive bounded coefficients, or regular positive piecewise smooth ones with natural flux matching, suffice.

For fixed endpoint values its exact scalar DtN matrix is

    N(p)=[[A,-B],[-B,C]],
    A>0, C>0, B>0, AC>B^2       (p>0).                   (24)

The quadratic form establishes positive definiteness. Positivity of the fundamental scalar solutions gives B>0. More explicitly the state (f,Pf') has transfer

    T_G=[[alpha,beta],[gamma,delta]],
    det T_G=1, beta>0, gamma>0,
    A=alpha/beta, B=1/beta, C=delta/beta,
    AC-B^2=gamma/beta>0.                                  (25)

Let j_s and j_l(theta) be orthonormal inclusions of the allowed physical endpoint algebras g_s and Ad_W(theta)g, of dimensions 21 and 12. Integrating their allowed physical traces gives the positive 33-dimensional matrix

    N_allowed(theta) =
      [[A I_21,-B j_s^T j_l(theta)],
       [-B j_l(theta)^T j_s,C I_12]].                      (26)

Set zeta=B^2/(AC) in (0,1), and Q_theta=j_l(theta)^T P_gs j_l(theta). A Schur complement gives

    det N_allowed(theta)=A^21 C^12 det(I_12-zeta Q_theta).  (27)

Here P_gs is orthogonal in the common invariant form. A simple-ideal-dependent density would require a different weighted calculation and is not assumed in (23).

The eigenvalues of Q_theta can be checked without solving the differential equation. The eight colour generators have eigenvalue one. In the inherited normalization ||X_PS||^2=nu=2/3 and ||T_R^3||^2=1. The two charged L_i directions, i=1,2, each have eigenvalue 1-sin^2(theta)/2. In the neutral orthonormal allowed basis (L_3,Y/sqrt(nu+1)), the projected Gram matrix is

    I_2 - [sin^2(theta)/2] v v^T,
    v=(1,1/sqrt(nu+1)).                                  (28)

It has eigenvalues one and 1-[(nu+2)/(nu+1)]sin^2(theta)/2. Thus Q_theta has nine eigenvalues one, two eigenvalues 1-sin^2(theta)/2, and one eigenvalue 1-(4/5)sin^2(theta). Substitution into (27) proves

    det N_allowed(theta)/det N_allowed(0)
       =[1+F_W sin^2(theta)]^2
                            [1+(8/5)F_W sin^2(theta)],
    F_W=B^2/[2(AC-B^2)]=1/(2 beta gamma)>0.                (29)

The full Dirichlet bulk cap is theta independent, since it is the same scalar problem in all H directions. Any exact interior elimination and endpoint basis normalization also cancels in this fixed-input relative determinant. Equation (29) is consequently the full degree-zero relative Gaussian determinant, not merely a boundary approximation. For constant P=Q=rho it reduces to F_W=1/[2sinh^2(pT)], independently of an artificial subdivision.

A useful bound follows directly from the transfer. For P=Q=rho put Z=beta gamma. The transfer equations give

    Z'=delta gamma/rho + p^2 rho alpha beta
       >=2p sqrt[Z(1+Z)].

Therefore beta gamma>=sinh^2(pT). For general P,Q the same argument replaces T by integral sqrt(Q/P)dy. This controls the ultraviolet relative determinant and its infrared endpoint behavior for regular finite intervals. It is independent of the shape of the common positive density.

## 7. Paired gauge, normal and ghost domain and Gaussian multiplicity

For (23), define the closed differential d f=D_y f, with Hilbert weights Q in degree zero and P in degree one. Its domain has the same allowed endpoint values as (26). Its adjoint is

    d-dagger v=-Q^-1 D_y(Pv),

with the projection of each outward P v onto its allowed endpoint algebra zero. Then A0=d-dagger d and A1=d d-dagger are positive self-adjoint paired operators. A0 has the essential endpoint reductions and their natural projected flux rows. A1 has the adjoint flux rows and the additional condition d-dagger v in Dom d. This defines the normal and ghost partners from the same actual gauge complex.

The index is topological and independent of the positive weights:

    h0-h1=dim g_s+dim g-dim h=21+12-25=8.                 (30)

At theta=0,pi the dimensions are h0=12,h1=4; at generic interior theta they are h0=9,h1=1. For p>0 spectral pairing gives uniformly, including these enhancements,

    Tr log(p^2+A1)-Tr log(p^2+A0)=-8 log(p^2).             (31)

In the common covariant real Gaussian prescription the four tangential components and complex ghost give (4/2-1)Tr log(p^2+A0). The normal component contributes (1/2)Tr log(p^2+A1). Their sum is

    (3/2)Tr log(p^2+A0)-4log(p^2).                        (32)

The last term cancels between Wilson backgrounds. Any fixed normalization of these weighted measures likewise cancels. There is no independent connector sigma Gaussian factor. Combining (29) and (32),

    Delta V_G(theta)=(3/2) integral d4p/(2pi)^4
      {2log[1+F_W sin^2(theta)]
                   +log[1+(8/5)F_W sin^2(theta)]}.         (33)

This nonnegative gauge contribution has equal global minima at theta=0 and pi for every profile in (23). The statement uses the zero-temperature R4 momentum prescription. It is a classical quadratic domain and leading relative determinant result, not an interacting quantum gauge-measure theorem.

## 8. Consequence and remaining freedom

The resolved construction makes progress on the action-selection question: independent seam kinetic lengths and a bridge are replaced by one local propagating segment, which also supplies the associated gauge kernel, transport, caps and complete derivative tower. Exact endpoint collars replace independent boundary constants by their specified propagation responses. These correlations are reviewable equations of a local action.

They do not yield the desired generic broken vacuum. The full transparent fermion characteristic is bc+x with b,c>0 for every regular real parent-scalar mass profile, as proved independently in the [fermion note](COMMON_ORIGIN_WILSON_2026-09-09_FERMIONS.md). Its fermionic contribution strictly decreases with x=sin^2(theta/2). Equation (33) is nonnegative and vanishes at x=1. Hence the combined leading potential is strictly higher than its pi-endpoint value for every x<1. A specified warp, common scalar measure, scalar mass profile or finite free connector does not evade this sign obstruction.

The remaining inputs are the geometric lengths and profile, the overall gauge normalization, any microscopic scalar mass, family multiplicity, physical endpoint reductions and the assumption of no extra microscopic endpoint action. If these profiles are arbitrary, their functional freedom has not been eliminated by changing notation. Deriving them requires additional parent dynamics. A successful next common-origin mechanism must supply operator structure beyond transparent parent-scalar transport and determine its new coefficients; adding independent matching data back by hand would not answer that question.
