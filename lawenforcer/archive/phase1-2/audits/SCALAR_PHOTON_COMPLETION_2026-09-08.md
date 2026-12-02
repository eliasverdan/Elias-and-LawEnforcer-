# Completing the primitive-selector soft photon insertion

8 September 2026. A new calculation in the unchanged selected S2, following [the charged gauge calculation](PHOTON_GAUGE_MATCHING_2026-09-08.md). The [checker](SCALAR_PHOTON_COMPLETION_2026-09-08_CHECKS.py) and [result](SCALAR_PHOTON_COMPLETION_2026-09-08_RESULT.json) are new artifacts. Frozen Cards, engines, prior results and the action remain unchanged.

**Result [THM/COND].** At the generic stationary target, the previously omitted primitive Wilson-selector insertion in the actual charged scalar/sigma determinant has the exact full-tower soft coefficient

    partial_theta Z_selector = -kappa cot(theta*)/(12 pi^2).       (1)

Here theta is the vector/cocharacter angle, w=cos(theta), and Z is the coefficient of -F_charge^2/4 in the same background Feynman convention as the preceding minimal charged calculation. At theta*=1, (1) is **-0.00542146532120596 kappa**. The coefficient kappa remains a free positive input; no empirical fitting or choice kappa=1 is made. Equation (1) closes this specified missing primitive charged-scalar loop insertion. It does not determine the complete physical on-shell photon-Higgs amplitude, finite matching functions or the quantum vacuum.

The positive sigma stiffness is retained through the joint A1 domain. Its disappearance from this particular zero-energy bulk resolvent is derived below, rather than imposed by replacing that domain. The Wilson Hessian is an ordered integral operator, generally of infinite rank; replacing it by a rank-one endpoint potential would miss (1).

## 1. Fixed action, physical coordinates and scope

Keep alpha=s=b=1 and c=c*, use the actual generic stationary theta*, with w*=cos(theta*) held fixed while differentiating the action. The numerical transcription checks register theta*=1, and also inspect several other generic target choices. L0 and kappa stay free and positive. Use the zero-base-Poisson-image/local R4 prescription and zero external momenta in the derivative expansion. This is not a finite-T3 scattering-state construction.

The primitive Einstein-frame potential at b=1 is

    U_W=kappa L0^-4 (w-w*)^2.

The [generator package](GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json) fixes the Spin(5) invariant metric to -Tr_5. The assembly's `so5_basis()` instead uses an auxiliary E frame orthonormal under -Tr_5/2 to compute adjoint rotations. The dynamical unit frame is e_A=E_A/sqrt(2). In particular the actual cocharacter M45 has physical norm squared two, although `generator_inner(M45,M45)` returns the auxiliary number one. Therefore

    f_theta^2=2/L0^2,       h=sqrt(2) delta_theta/L0.              (2)

This normalization follows by integrating the long bulk F_mu5 kinetic term; the harmonic Wilson mode has zero boundary sigma component. It introduces no second scalar kinetic term. The tree neutral scalar mass from this selector is m_h^2=kappa sin^2(theta*)/L0^2. Equation (2) is a tree normalization. Quantum pole normalization and mixing must still be included in a physical LSZ amplitude.

The primitive reduction involution on the long spinor is the Spin(4) chirality involution. Its conjugation by the allowed long junction sigma group Spin(4) times U(1)_X is trivial. Thus this particular invariant w has no sigma-coordinate dependence in the fixed fundamental presentation. The gauge/sigma kinetic action remains curved and fully coupled. This assertion is specific to this primitive reduction invariant, not to the sigma-dressed fermion maps, which do have nonzero sigma vertices.

Charged first variations of w vanish on the neutral ray. At its stationary target the charged Hessian of U_W is consequently zero, but its angle derivative is

    T_theta = -2 kappa sin(theta*) L0^-2 H_w,                     (3)

where H_w is the dimensionless charged Hessian of w in the dynamical unit e frame. The factor L0^2 converting coordinate Hessians to canonical four-dimensional scalar Hessians has been included. This is a same-fixed-action derivative, not a derivative obtained by moving w* with theta.

## 2. The ordered Wilson Hessian in the actual charged frame

The [existing transport proof](FOUNDATION_REFERENCE_TAME_2026-09-08.md), equations W1-W3, gives both the endpoint and Volterra terms. In the present constant background their contraction becomes particularly simple. Use r in [0,1], set T=M45, and transport a physical long fluctuation into the connection-free frame. Then W=exp(-theta T), and for ordered points r>t the vector-representation kernel is

    K_plus,AB = e5^T W e_A e_B e5,
    H_w(r,t)=K_plus for r>t,  H_w(r,t)=K_plus^dagger for r<t.     (4)

The value on the diagonal does not affect the integral operator. The spinor primitive trace equals this vector contraction: conjugation of the chirality gamma matrix transports its vector index. This also reproduces w=cos(theta) and the actual constant transverse variation w=cos(sqrt(theta^2+epsilon^2)).

There are three complex long charge-one lines. After harmless phases choose them as the inert line, the M14/M24 line and the M15/M25 coset line. In that basis

    K_plus = (1/2) [[0,0,0],[0,0,-sin(theta)],[0,0,-cos(theta)]]. (5)

The one-half is indispensable: each dynamical generator is the auxiliary generator divided by sqrt(2). The short fields and finite sigma states have zero selector Hessian; their propagator coupling will nevertheless affect the long Green function.

For sin(theta) nonzero, K_plus-K_plus^dagger is nonzero. Differentiating the Volterra output on the nonzero charged two-plane yields a nonzero multiple of the input. Restricting to smooth compactly supported inputs of zero integral removes any constant endpoint term and leaves this infinite-dimensional range. Thus (4) is not finite rank. Its kernel is bounded and square-integrable, so H_w is a bounded Hilbert-Schmidt operator. In particular its operator norm in these units is at most 1/2, using the integral-row bound and ||K_plus||=1/2.

A direct independent check uses A_r=theta M45+epsilon M15. The unnormalized epsilon Hessian is -sin(theta)/theta. The physical fluctuation coordinate is chi=sqrt(2)epsilon/L0. Together with (2), the primitive canonical cubic coefficient multiplying h chi^2/2 in the potential is

    g_hchichi = kappa sin^2(theta*)/[sqrt(2) L0 theta*].          (6)

At theta*=1 it is 0.500683515639181 kappa/L0. This is a normalized matrix element on an admissible constant coset profile, not the identification of that profile with a mass eigenmode. Its charged source respects the actual A1 form row; no extra scalar is introduced.

## 3. Exact zero-energy bulk Green function from the joint A1 domain

Let d and d^dagger be the actual factor in [INTERACTING_DOMAIN_RESIDUE](INTERACTING_DOMAIN_RESIDUE_2026-09-07.md), equations (8)-(9). In the charged sector A1=d d^dagger has no kernel for sin(theta) nonzero. To find its inverse on a long bulk source f, write

    u=d^dagger(v,eta),        d u=(f,0).

The finite component of the second equation is C gamma_J u=0. Since C has full rank onto the three complex charged sigma coordinates, the allowed junction value of u must lie in ker C: the common weak charged line. The joint adjoint row then says that the conormal v has zero pairing with that line. The remaining allowed components determine eta uniquely. They are not set to zero separately. This explains why B's positive eigenvalues do not enter the bulk block at zero energy. At nonzero energy, the sigma equation contains the sigma state itself and this simplification does not apply.

Work in units L0=1, after removing the constant connection. Let j=(j_s,j_l) be a normalized common charged junction vector in the actual five-complex-component bulk frame. Its short and long squared norms are both 1/2. Let F be the 3 by 2 isometric matrix of allowed long far values, and n its orthogonal unit complement. At generic angle n^dagger j_l is nonzero. With a long source only,

    v_s(r)=(ell_s-r) j_s a,
    v_l(r)=z-r j_l a-integral_0^r(r-t) f(t) dt,
    a=E integral_0^1 f(t)dt,    E=-n^dagger/(n^dagger j_l).      (7)

Here ell_s=1/4 and rho_s=4. The far value and derivative rows, and the common junction row, are

    F^dagger v_l(1)=0,    n^dagger v_l'(1)=0,
    j_l^dagger v_l(0)+c a=0,    c=rho_s ell_s ||j_s||^2=1/2.    (8)

The short source is zero and its far scalar value vanishes, as required by the original fully allowed short-far ghost values. Equations (7)-(8) follow directly from the two first-order domain equations; they are not guessed scalar Robin conditions.

Set S to the 3 by 3 matrix with first two rows F^dagger and last row j_l^dagger, and define

    A=S^-1 [[F^dagger(j_l E+I)];[-c E]],
    D=S^-1 [[-F^dagger];[0]],       B=-j_l E.

Then the long-long bulk block of the complete inverse is exactly

    G(r,t)=A+t D+r B-(r-t)_+ I.                                (9)

Its derivative has the unit jump needed for -partial_r^2 G=delta I. The actual matrix construction verifies Hermitian reciprocity G(r,t)=G(t,r)^dagger and every row in (8). Positivity and uniqueness also follow from invertibility of charged A1. The absent explicit B_g in (9) is therefore a proved zero-resolvent property of the coupled augmented operator, not a removal of sigma from the model.

## 4. Full-tower contraction and photon coefficient

The dimensionless full complex trace is obtained by integrating (9) against (4). On r>t the three elementary integrals have weights 1/2, 1/6 and 1/3. Hence

    Tr_complex(A1^-1 H_w)
      =2 Re tr{[A/2+(D+I)/6+(B-I)/3] K_plus^dagger}
      =-2 cos(theta)/sin^2(theta).                            (10)

For an independent exact reduction, choose

    j_l=(1,1,0)^T/2,
    F=[[1,0],[0,cos(theta)],[0,-sin(theta)]],
    n=(0,sin(theta),cos(theta))^T,    c=1/2.

Inserting these into (7)-(10) is ordinary three-dimensional rational matrix algebra. The checker obtains -2 c_theta(c_theta^2+s_theta^2)/s_theta^2 and reduces the trigonometric identity exactly. A separate calculation imports the actual Card, physical B kernel and transported charged frames and agrees to floating precision. No normal eigenvalue roots or KK cutoff occur in this evaluation.

There is also explicit spectral convergence. Positive A1 eigenvalues pair with the actual A0 spectrum. The previous charged counting bound gives, for N>5,

    sum_(n>N) lambda_n^-1 <= (2 ell_s+3)^2/[pi^2(N-5)]

in these dimensionless units. Since ||H_w||<=1/2,

    |tail Tr(A1^-1 H_w)| <= (2 ell_s+3)^2/[2 pi^2(N-5)].       (11)

This justifies taking the full trace and differentiating the finite part of the scalar mass threshold with the common regulator. It is distinct from a claim that the corresponding vacuum-energy/tadpole integral is UV finite; that integral has additional four-dimensional momentum powers.

For a complex unit-charge scalar, the orbital Feynman-parameter weight integrates to integral_0^1(1-2x)^2 dx=1/3. In the already selected Z convention its mass threshold is -log(m^2/mu^2)/(48 pi^2). Equivalently its charge-normalized heat F^2 coefficient has this derivative. The use of mass derivatives for soft photon coefficients is the ordinary [low-energy theorem](https://arxiv.org/pdf/1206.7120); here the actual graph contraction and its convergence are independently supplied by (7)-(11).

At first order in the scalar mass insertion (3), this gives

    partial_theta Z_selector
      =-Tr_complex(A1^-1 T_theta)/(48 pi^2)
      =kappa sin(theta) Tr_complex(A1_dimless^-1 H_w)/(24 pi^2),

which is (1). The L0^2 inverse mass and L0^-2 insertion cancel. There is one complex charge-one trace, not a doubled real trace. The minimally paired charged scalar was already included in the previous vector/sigma/ghost determinant; only its additional selector mass insertion is added here, not another full scalar determinant.

Therefore the completed **minimal gauge plus primitive-selector** angle coefficient at the stationary target is

    partial_theta Z_(gauge+selector)
       =[7/(8 pi^2)-kappa/(12 pi^2)] cot(theta*)
       =(21-2 kappa) cot(theta*)/(24 pi^2).                   (12)

At theta*=1 this is 0.0569253858726625-0.00542146532120596 kappa. Adding the [previous full charged fermion result](PHOTON_FERMION_MATCHING_2026-09-08.md) in that same convention gives

    partial_theta Z_(charged minimal + selector)
      =-2 cot(theta*/2)/(3 pi^2)
          +(21-2 kappa) cot(theta*)/(24 pi^2).                 (13)

At theta*=1 this is **-0.0667194025317854-0.00542146532120596 kappa**. Equations (12)-(13) neither fix the absolute F^2 matching constant nor exclude further finite Wilson-dependent F^2 functions. They assemble the named determinant blocks without asserting that these exhaust every interacting one-loop contribution of S2.

## 5. Physical interpretation, review and remaining requirements

The tree-normalized soft h coefficient is (L0/sqrt(2)) partial_theta Z. With the photon normalized at a chosen renormalized Z_gamma, the local Lagrangian coefficient is -h F_can^2 (partial_h Z)/(4 Z_gamma). Fixing Z_gamma at one vacuum does not determine its scalar derivative. A physical scalar decay also requires the renormalized scalar mass/pole normalization, the full momentum dependence and all other sectors. Zero scalar momentum is off shell when m_h is nonzero; using it for a decay is a derivative expansion requiring a separately justified mass hierarchy.

This distinction also matters for coordinates and gauge fixing. Equation (1) is calculated in the affine connection presentation with the physical sigma tangent measure and background Feynman gauge. The omitted selector Hessian is restored in that same convention. A nonlinear gauge-orbit coordinate change can move equation-of-motion terms between the potential Hessian, connection and derivative vertices. Dropping the latter would not turn a derivative of the minimal determinant into the full vertex. No gauge-independent on-shell soft theorem is asserted solely from (12).

An independent review identified and repaired an initial physical normalization error before promotion: the auxiliary half-trace transfer frame had been used as the dynamical frame. The corrected formulas above include the required one-half in (5) and sqrt(2) in (2). The checker now includes explicit auxiliary and physical Gram controls, and all **27** controls pass. It checks the actual charged domain rows, Hermitian Green function, exact polynomial contraction, independent symbolic trace, scalar orbital factor and the normalized constant-coset witness. Floating residuals remain diagnostics, not directed numerical certificates. Read the [independent review](SCALAR_PHOTON_COMPLETION_2026-09-08_REVIEW.md) for the accepted scope.

Closed here: the formerly missing primitive-selector charged-scalar contribution to the fixed-action, fixed-convention one-loop soft photon coefficient, with actual A1 domain and every graph mode retained. Still required for the requested physical completion: the finite matching coefficients, remaining interacting sectors and scalar momentum dependence, complete renormalized vacuum/stress equations, LSZ data, quantum gauge-identity restoration and UV input. This calculation does not assign arbitrary values to those independent data.
