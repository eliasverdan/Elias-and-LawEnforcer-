# Exact gauge Wilson determinant of the protected hard weld

9 September 2026. Independent analytic derivation for the classical quadratic module in [the protected junction domain](PROTECTED_PARENT_JUNCTION_2026-09-09_DOMAIN.md). Both complete edges carry H=(SU(4) x Spin(5))/diag Z2, their connections are welded at J, and their far reductions are G_s and G. No sigma is present. All bulk gauge densities and both lengths are positive. The selected domain has no localized gauge kinetic terms. This note performs no numerical scan and imports no old vacuum determinant values.

**Result.** In a common real Gaussian prescription, the entire Wilson-dependent gauge/normal/ghost determinant is

    Delta V_g(theta)=(3/2) integral d^4p/(2 pi)^4
        {2 log[1+F_W(p) sin^2 theta]+log[1+F_Z(p) sin^2 theta]},  (1)

relative to theta=0, with explicit positive F_W,F_Z below. For every allowed positive bulk density and length, F_W<F_Z<2F_W. Consequently this gauge contribution has equal global minima at theta=0 and pi and a maximum at pi/2. It supplies a restoring force toward the enhanced endpoints and cannot by itself select a generic interior vacuum. This is a statement about the gauge contribution; it does not determine the fermion force or the complete vacuum.

## 1. Conventions and invariant forms

Write ell_s,ell_l>0 for the two edge lengths and p>0 for Euclidean four-momentum magnitude. In an orthonormal reference Lie-algebra frame let

    rho_e=rho_e,4 I_su4 + rho_e,5 I_spin5,      rho_e,a>0.

Use the inherited standard invariant forms 2 tr_4 on Hermitian SU(4) generators and -tr_5 on anti-Hermitian Spin(5) generators, equivalently 2 tr_spinor4 on Hermitian Spin(5) generators. These are the forms in the [generator coordinate package](GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json), not a claim that H forces their relative scale. The four independent densities can absorb a different declared simple-factor normalization.

The physical hypercharge generator is

    Y=X_PS+T_R^3,
    X_PS=diag(1,1,1,-3)/6,
    ||T_R^3||^2=1,   ||X_PS||^2=nu=2/3.                    (2)

The formulas below also apply with any declared positive nu after the corresponding generator normalization is changed consistently. An ordinary orthogonal projection onto Y is incorrect if rho_l,4 differs from rho_l,5: the natural far Neumann condition uses the weighted conormal.

Choose a transport gauge with a common junction frame, the short far algebra g_s fixed and the long far algebra Ad_W(theta) g. The Wilson ray is an SO(5) vector rotation through theta in the 4-5 plane, with its Spin(5) lift on fermions. The gauge determinant depends on the vector angle theta. The rotation acts trivially on SU(4), and Ad_W commutes with each rho_e.

## 2. Exact weighted interval Dirichlet-to-Neumann map

First consider one edge of length ell, density rho, fixed junction value a, and far value u constrained to an allowed subspace k. For fixed a,u the on-shell quadratic action of -d_y^2+p^2 is

    (p/2){coth(p ell)[<a,rho a>+<u,rho u>]
                      -2 csch(p ell)<a,rho u>}.

Let j be any full-rank inclusion matrix for k. Varying u=j z gives

    u=sech(p ell) P_k^rho a,
    P_k^rho=j(j^T rho j)^(-1)j^T rho.                       (3)

This is the rho-orthogonal projection. It need not be symmetric in the reference Euclidean frame, but rho P_k^rho is symmetric positive semidefinite. The exact positive junction kernel is

    N_e(p)=p rho_e [coth(p ell_e) I
                 -(coth(p ell_e)-tanh(p ell_e))P_k_e^rho_e]. (4)

Thus the common welded junction kernel is K_theta=N_s+N_l(theta). It is symmetric positive definite for p>0. Equation (4) automatically implements the gauge-value equality and the sum of weighted conormals; it is not two independently chosen scalar Robin coefficients for X and T_R^3.

An equivalent expression avoiding non-symmetric projectors is

    N_e=p coth(p ell_e) rho_e
       -p[coth(p ell_e)-tanh(p ell_e)]
                    rho_e j(j^T rho_e j)^(-1)j^T rho_e.     (5)

This is a robust full-matrix formula for a numerical implementation. The long inclusion is j_l(theta)=Ad_W(theta) j_G. Its weighted Gram matrix j_l(theta)^T rho_l j_l(theta)=j_G^T rho_l j_G is independent of theta.

## 3. Caps and determinant normalization

Integrating an interval with both endpoint values fixed supplies its Dirichlet-Dirichlet bulk determinant. Integrating its allowed far trace supplies the finite Gaussian cap with quadratic matrix

    p coth(p ell_e) j_e^T rho_e j_e.

The remaining Gaussian integration over the one common junction value supplies det K_theta. There can also be fixed trace-measure/normalization factors depending on densities, lengths and chosen bases. Every such cap and normalization is theta-independent: the bulk operator is the same, the far allowed dimensions are fixed, Ad_W is orthogonal in the invariant forms, and its weighted Gram matrix was shown constant above.

Consequently, with the same endpoint measures and paired spectral prescription,

    Det(p^2+A0(theta))/Det(p^2+A0(0))
                       =det K_theta(p)/det K_0(p).          (6)

Equation (6) is the full interval relative determinant. It does not drop a theta-dependent far cap, truncate the graph tower, or divide by a zero-momentum characteristic. All formulas are used at p>0, including at enhanced endpoints. No absolute determinant normalization is inferred from the relative identity.

## 4. Reduction to three positive factors

Define, for e=s,l,

    t_e=tanh(p ell_e),   c_e=coth(p ell_e),   a_e=c_e-t_e>0,

and set

    A=rho_s,5 t_s+rho_l,5 c_l,
    B=rho_s,5 c_s+rho_l,5 c_l,
    C=rho_s,4 t_s+rho_l,4 c_l,
    D5=1-rho_l,5 a_l/A
       =(rho_s,5 t_s+rho_l,5 t_l)/A>0,
    D4=1-rho_l,4 a_l/C
       =(rho_s,4 t_s+rho_l,4 t_l)/C>0.                      (7)

Eight colour directions and six SU(4)/[SU(3) x U(1)] directions have no theta dependence and cancel from (6). Their junction eigenvalues are respectively p(rho_s,4 t_s+rho_l,4 t_l) and p C. Only the eleven-dimensional space X_PS plus spin(5) remains.

Let L_i,R_i be orthonormal SU(2)_L/R generators in spin(4), and let V_i, i=1,2,3, be the orthonormal coset generators mixed by the 4-5 rotation. The remaining coset generator in the 4-5 plane is unchanged. On each three-dimensional span (L_i,R_i,V_i),

    L_i(theta)=[(1+cos theta)/2]L_i
                +[(cos theta-1)/2]R_i+(sin theta/sqrt(2))V_i,
    R_i(theta)=[(cos theta-1)/2]L_i
                +[(1+cos theta)/2]R_i+(sin theta/sqrt(2))V_i. (8)

Before subtracting the long allowed-projector term, K/p is diagonal with entries A on L_i,R_i, B on V_i, and C on the normalized X direction. For i=1,2 the long projector subtracts just a_l rho_l,5 |L_i(theta)><L_i(theta)|. Put u=sin^2(theta)/2 and delta=1/A-1/B>0. Its one-dimensional matrix-lemma contraction is

    <L_i(theta),diag(A,A,B)^(-1)L_i(theta)>=1/A-u delta.

Dividing by its theta=0 value gives one factor 1+F_W sin^2 theta for each of these two real charged sectors, where

    F_W= a_l rho_l,5 delta/(2D5)
       =rho_s,5 rho_l,5 a_s a_l
          /[2 B(rho_s,5 t_s+rho_l,5 t_l)] >0.               (9)

The neutral span is (X_hat,L_3,R_3,V_3), with X_hat=X_PS/sqrt(nu). Its long weighted projector has the two rank-one terms

    rho_l,5 |L_3(theta)><L_3(theta)|,
    |v_Y(theta)><v_Y(theta)|,
    v_Y=(rho_l,4 sqrt(nu) X_hat+rho_l,5 R_3(theta))
                                      /sqrt(nu rho_l,4+rho_l,5).

Both are multiplied by a_l in K/p. The factor rho in v_Y is essential. In the two-rank matrix lemma the needed contractions are

    <L_theta,D^-1 L_theta>=<R_theta,D^-1 R_theta>=1/A-u delta,
    <L_theta,D^-1 R_theta>=-u delta,
    <X_hat,D^-1 X_hat>=1/C.                                (10)

The terms quadratic in u cancel between the product of diagonal contractions and the squared cross contraction. The neutral determinant ratio is exactly 1+F_Z sin^2 theta, with

    F_Z=F_W [nu rho_l,4 D4+2 rho_l,5 D5]
                  /[nu rho_l,4 D4+rho_l,5 D5].              (11)

The unused fourth coset direction has eigenvalue p B and cancels. Combining all blocks gives the full real degree-zero determinant identity

    det K_theta/det K_0
               =[1+F_W sin^2 theta]^2[1+F_Z sin^2 theta].  (12)

All quantities in the denominator of (9)-(11) are strictly positive. In particular F_W<F_Z<2F_W for finite positive parameters and nu>0. Equation (12), rather than a difference of two nearly equal 25 by 25 log determinants, is a numerically stable implementation target once a calculation is registered.

## 5. Equal-density simplification and consistency limits

If all four simple-factor densities equal the same positive rho, the hard gauge weld is homogeneous and its answer depends only on T=ell_s+ell_l:

    F_W=1/[2 sinh^2(pT)],
    F_Z=[(nu+2)/(nu+1)]F_W=(8/5)F_W for nu=2/3.            (13)

The simplification follows directly from the hyperbolic addition identity

    (c_s+c_l)(t_s+t_l)=sinh^2(pT)
                            /[sinh(p ell_s)cosh(p ell_s)
                              sinh(p ell_l)cosh(p ell_l)].

It does not assume that a generic unequal-density weld is transparent. With equal densities on each ideal separately, but a different common SU(4) and Spin(5) density, F_W remains 1/[2 sinh^2(pT)] while the neutral multiplier is (nu rho_4+2rho_5)/(nu rho_4+rho_5).

For a useful infrared check define

    E4=rho_s,4 ell_s+rho_l,4 ell_l,
    E5=rho_s,5 ell_s+rho_l,5 ell_l,
    C5=ell_s/rho_s,5+ell_l/rho_l,5.

Then

    F_W=1/(2p^2 C5 E5)+O(1),
    F_Z/F_W -> (nu E4+2E5)/(nu E4+E5).                    (14)

The tree aligned gauge normalizations obey g_W^(-2)=E5 and g_Y^(-2)=nu E4+E5 in these forms, so the second ratio is 1+g_Y^2/g_W^2. This checks the weighted-hypercharge treatment. It is not an observed coupling calibration.

At large p,

    F_W=[8rho_s,5rho_l,5/(rho_s,5+rho_l,5)^2]
                                      exp[-2p(ell_s+ell_l)](1+o(1)),
    0<F_Z<2F_W.                                            (15)

The Wilson-dependent force consequently requires a round trip between the separated symmetry-breaking endpoints; it is exponentially ultraviolet suppressed. This is a property of the specified Gaussian operator, not all-order independence from local matching data.

## 6. Full gauge, normal and ghost multiplicity

The hard-weld differential and its adjoint are those of the domain note. There are 50 bulk degree-zero gauge coordinates, 25 junction continuity constraints and 4+13 far essential restrictions, so

    index d=h0-h1=50-25-4-13=8.

The positive spectra of A0=d†d and A1=dd† pair with identical multiplicity. Therefore, for p>0 in a common paired spectral prescription,

    Tr log(p^2+A1)-Tr log(p^2+A0)=(h1-h0)log p^2=-8 log p^2. (16)

At alignment h0=12,h1=4; at generic angle h0=9,h1=1. Their separate jumps do not change (16). The trace difference in (16) is defined through that exact pairing, not by unrelated absolute determinant subtractions.

Four real tangential vector components give 4/2 Tr log(p^2+A0); the complex ghost gives -Tr log(p^2+A0); the real normal component gives 1/2 Tr log(p^2+A1). Their sum is

    (3/2)Tr log(p^2+A0)-4log p^2.                          (17)

The last term is theta-independent and cancels in the Wilson-relative energy. Equations (6),(12),(17) establish (1). There is no additional sigma determinant, no separate elementary Higgs determinant and no extra charged realification factor. The exponent two in (12) already counts the two real charged directions. Any gauge-volume zero modes are treated by the same limiting/relative prescription, never by a false inverse at p=0.

The momentum integral in (1) is the zero-temperature, infinite-volume Euclidean R4 integral. A finite spatial torus, thermal Matsubara prescription or absolute vacuum-energy normalization is a different calculation. No global gauge determinant phase or interacting BV identity is selected here.

## 7. Analytic sign of the gauge force

Using the R4 radial measure, (1) is

    Delta V_g=3/(16pi^2) integral_0^infinity dp p^3
           {2log[1+F_W sin^2 theta]+log[1+F_Z sin^2 theta]}.

At fixed positive input parameters the integrand is nonnegative and vanishes precisely when sin theta=0. Its derivative is

    V_g'(theta)=3sin(2theta)/(16pi^2) integral dp p^3
           [2F_W/(1+F_W sin^2theta)+F_Z/(1+F_Z sin^2theta)]. (18)

It is strictly positive on (0,pi/2) and strictly negative on (pi/2,pi). Thus the gauge contribution has two equal enhanced-endpoint minima and its unique interior ray stationary point is a maximum. Equality of endpoint gauge energies does not identify the two endpoints as gauge-equivalent configurations of the complete fermion theory. The equality is an exact symmetry of this gauge determinant, visible directly in its sin^2 dependence.

The endpoint curvature is positive and finite:

    V_g''(0)=3/(8pi^2) integral dp p^3(2F_W+F_Z)>0.          (19)

At pi/2 the corresponding expression has a minus sign and denominators 1+F. By the unbroken G symmetry, the enhanced-point quadratic scalar form treats the four Higgs tangent components consistently; (19) is not evidence for a stable generic broken vacuum. Converting curvature into a pole requires the new canonical scalar normalization and momentum-dependent corrections.

Equations (14)-(15) justify convergence of the energy, first derivative and endpoint second derivative. The fourth derivative at an enhanced endpoint can have the usual infrared logarithm because p^3 F^2 behaves as 1/p there. No finite endpoint quartic is asserted. At a generic interior theta the denominators regulate that particular small-p derivative behavior.

## 8. Scope for the registered vacuum test

This note supplies an analytic, all-positive-input sign theorem for the **minimal gauge block** of the protected hard weld, and its exact full-tower determinant. It does not prove the sign of the completed fermion determinant. The actual uniform junction chirality, far mixed projectors, bridge and kinetic coefficients must be used to calculate that determinant afresh. A fermion force can compete with (18); no conclusion about the full vacuum follows by reusing the older S2 charged or neutral scans.

Localized gauge kinetic terms, additional boundary normal operators, higher-derivative bulk terms and a finite-stiffness sigma link are not part of the domain analyzed here. Their coefficients are permitted inputs in enlarged theories and can change the quadratic factors. The formula is therefore exact within the registered minimal operator, not a theorem for every H-protected action. No numerical result, vacuum tuning, observed input or scalar/PQ/gravity completion is claimed in this analytic supplement.
