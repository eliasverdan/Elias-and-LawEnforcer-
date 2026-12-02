# Full gauge Casimir determinant and branch-length variations

9 September 2026. Independent analytic supplement for the graph in [the branched gauge audit](BRANCHED_FAR_CAP_2026-09-09_GAUGE.md). The core has algebra H of dimension 25 and length T, its short reduction has dimension 21, and its long root has algebra G of dimension 12. There are N identical G terminal branches of length delta. All fields use the same positive common-trace density. This note retains the caps that canceled in a fixed-length Wilson comparison. It derives the gauge nonlocal vacuum kernel, its length and angular derivatives, small- and large-length limits, and a volume-preserving branch-shape Hessian. No numerical vacuum scan is performed.

**Result.** Subtracting the high-momentum local Weyl and vertex terms gives an explicit positive-product gauge characteristic with every nonlocal cap retained. Gauge Casimir energy alone diverges positively as delta^-4 for N>=2. With the previously fixed 24 fermion-pair multiplicity, the complete minimal gauge-plus-fermion coefficient instead is negative, so finite affine vacuum densities and vertex tensions cannot remove the short-branch runaway within this continuum module. Independently, volume-preserving unequal-length directions have a negative total Hessian for N>=3 at every Wilson angle, and for N=2 at either enhanced endpoint. Permutation symmetry does not remove those physical shape directions.

## 1. Exact degree-zero characteristic before local subtraction

Set

    u=pT, v=p delta, S=sinh u, C=cosh u,
    s=sinh v, c=cosh v, z=N tanh v,
    Hcap=S c+N C s=c(S+zC).                               (1)

All formulas initially use p>0. In the gluing convention specified for this task, the core fixed-value cap is (S/p)^25 and the N branch caps together are (s/p)^(12N). The complete endpoint matrix is the (33+12N)-dimensional matrix derived in the preceding gauge audit, with its actual H/G root Dirichlet condition.

Integrating the leaf values contributes [rho p coth v]^(12N). The remaining 33-dimensional determinant at theta=0 is

    [rho p coth u]^9
           [(rho p)^2(1+N coth u tanh v)]^12.

For arbitrary theta it is multiplied by

    A_theta=[1+F_W sin^2(theta)]^2
                          [1+(8/5)F_W sin^2(theta)],
    F_W=1/[2S(S+zC)].                                    (2)

Consequently the full degree-zero characteristic, before deleting any cap, is

    D_G,raw = C_measure rho^(33+12N) p^8
           S^4 C^9 Hcap^12 c^[12(N-1)] A_theta.           (3)

Here C_measure contains only fixed endpoint/interior determinant normalization constants. The displayed rho power is the one in the supplied unnormalized endpoint gluing formula. Canonical trace measures can remove or change such local constant prefactors. They do not change any T-, delta- or theta-dependent term derived below. In particular, (3) has exactly the high-frequency propagation length 25T+12N delta. At theta=0 its small-p power is p^24, consistent with the twelve degree-zero zero modes. At a generic angle it is p^18, consistent with nine such zero modes.

For N=1, Hcap=sinh[p(T+delta)] and c^[12(N-1)]=1. This recovers four core Dirichlet-Dirichlet towers, nine core mixed towers and twelve allowed towers propagating through the full length T+delta at an enhanced angle. This useful limit would fail if a branch cap had been omitted.

## 2. Explicit local subtraction and the full nonlocal kernel

Define dimensionless variables

    a=exp(-2pT), b=exp(-2p delta),
    r=(N-1)/(N+1),
    P=1+r a-r b-a b.                                    (4)

For N>=1, P>0 at p>0. A numerically stable, manifestly positive form is

    P=[(1-a)(1+b)+N(1+a)(1-b)]/(N+1),                    (5)

where 1-a and 1-b can be computed using expm1 at small momentum. The raw logarithm (3) has the exact decomposition

    log D_G,raw = log C_measure +(33+12N)log rho+8log p
      +(25T+12N delta)p
      -(25+12N)log 2+12log(N+1)+log Ghat.                (6)

Dimensionful logarithms in this display refer to the same fixed reference scale in the determinant prescription. The polynomial momentum term is the local bulk Weyl term. The log p and constant terms belong to the local scale/vertex normalization. They must be tracked before subtraction; arbitrarily dropping different pieces at different N would not be an absolute calculation.

The remaining nonlocal logarithm is

    log Ghat=4log(1-a)+9log(1+a)+12log P
               +12(N-1)log(1+b)+log A_theta.            (7)

Every factor tends to one at high momentum, so this expression has no remaining local Weyl term. The c^[12(N-1)] factor and the angle-independent root contribution P^12 are retained. They are essential to length dynamics even though they disappeared from the earlier angular ratio.

A polynomial form avoids rational cancellations from A_theta. Put y=sin^2(theta), kappa=8/5 and

    R=(1-a)P,
    U=(1-r)a(1+b),
    Q_W=R+Uy,             Q_Z=R+kappa Uy.

Then exactly

    Ghat=(1-a)(1+a)^9 P^9 (1+b)^[12(N-1)] Q_W^2 Q_Z.     (8)

All factors are positive at p>0. Equation (8) is suitable for a full joint-length implementation; it is not a replacement of the absolute determinant by its theta-dependent ratio. In particular

    F_W=U/R.

## 3. Physical gauge multiplicity and the index term

The actual closed graph differential d and its adjoint have index h0-h1=8. The leaf rows force every harmonic branch one-form to vanish; the four enhanced or one generic Wilson one-form remains supported on the core. The degree-zero harmonic dimensions are twelve at theta=0,pi and nine at generic theta.

Thus at p>0 the paired positive spectra give

    Tr log(p^2+A1)-Tr log(p^2+A0)=-8log(p^2).

Four real tangential components, the complex ghost and one real normal component yield the full expression

    Gamma_G(p)=(3/2)log Det(p^2+A0)-4log(p^2).            (9)

The index term in (9) must be included before removing the local terms. For example the 8log p in (6) becomes 12log p after multiplication by 3/2, while the index supplies -8log p, leaving a local 4log p. Neither term depends on T, delta or theta at fixed topology. They vanish as scale-free integrals in a corresponding dimensional prescription, or are absorbed with the other local vacuum/vertex terms in a cutoff prescription. They do not supply an omitted length force.

The nonlocal gauge Casimir energy therefore is

    V_G,Cas(T,delta,theta;N)
       =3/(16pi^2) integral_0^infinity dp p^3 log Ghat.   (10)

This uses the same zero-temperature R4 prescription and real gauge multiplicity as the angular audit. No extra sigma determinant is present. The normalization rho drops out of this free spectral Casimir term once the local constant measure factors are removed; it still enters tree kinetic coefficients and local matching data.

## 4. Whole-kernel derivatives for a joint vacuum calculation

Let L=log Ghat as in (8). For fixed N, take a,b,y as independent intermediate variables. The elementary derivatives needed for stable analytic differentiation are

    P_a=r-b, P_b=-r-a, P_ab=-1, P_aa=P_bb=0,
    R_a=-P+(1-a)(r-b), R_b=-(1-a)(r+a),
    R_aa=-2(r-b), R_bb=0, R_ab=r-1+2a,
    U_a=(1-r)(1+b), U_b=(1-r)a,
    U_ab=1-r, U_aa=U_bb=0.                               (11)

For c_j=1 or kappa, Q_j=R+c_j U y, so Q_j,i and Q_j,ij follow directly, including Q_j,y=c_j U, Q_j,ay=c_j U_a and Q_j,by=c_j U_b. All other derivatives can be obtained from

    partial_i log f=f_i/f,
    partial_i partial_j log f=f_ij/f-f_i f_j/f^2,

applied to

    L=log(1-a)+9log(1+a)+9log P
                    +12(N-1)log(1+b)+2log Q_W+log Q_Z.  (12)

In particular,

    L_a=-1/(1-a)+9/(1+a)+9P_a/P
                              +2Q_W,a/Q_W+Q_Z,a/Q_Z,
    L_b=9P_b/P+12(N-1)/(1+b)
                              +2Q_W,b/Q_W+Q_Z,b/Q_Z,
    L_y=2U/Q_W+kappa U/Q_Z.                              (13)

At fixed physical momentum p, the required coordinate derivatives are

    L_T=-2pa L_a,          L_delta=-2pb L_b,
    L_theta=sin(2theta)L_y,
    L_TT=4p^2(a^2 L_aa+a L_a),
    L_delta,delta=4p^2(b^2 L_bb+b L_b),
    L_T,delta=4p^2ab L_ab,
    L_theta,theta=sin^2(2theta)L_yy+2cos(2theta)L_y,
    L_T,theta=-2pa sin(2theta)L_ay,
    L_delta,theta=-2pb sin(2theta)L_by.                   (14)

Multiplying these kernels by 3p^3/(16pi^2) and integrating gives the corresponding nonlocal derivatives. If an implementation rescales p by a changing length before differentiating, its Jacobian and momentum dependence must also be differentiated; (14) assumes p is held fixed.

The scale-free Casimir term obeys

    V_G,Cas(sT,s delta,theta)=s^-4 V_G,Cas(T,delta,theta),
    T V_T+delta V_delta=-4V.                             (15)

This identity is an independent check on the full length derivatives. Local vacuum densities need not obey it.

## 5. Short branches: the semi-infinite-core coefficient

For fixed T>0 and delta tending to zero, the leading divergent contribution has p of order 1/delta. The core is then effectively semi-infinite: a tends to zero at fixed v=p delta. Equation (7) gives

    L_short(v)=12{log[1-r exp(-2v)]
                       +(N-1)log[1+exp(-2v)]}.          (16)

The first term is the coupled uniform branch channel reflecting from the core/root. The second is the N-1 orthogonal terminal channels. Summing N isolated mixed-boundary branch energies would miss the first term and give the wrong coefficient.

Use the exact integrals

    integral_0^infinity dv v^3 log(1-q exp(-2v))
                                  =-(3/8)Li_5(q),
    integral_0^infinity dv v^3 log(1+exp(-2v))
                                  =(45/128)zeta(5).     (17)

The leading gauge Casimir energy is

    V_G,Cas = C_G(N)/delta^4 + V_G,core(T,theta)+o(1),
    C_G(N)=27/(32pi^2)
            {[(15/16)(N-1)zeta(5)]-Li_5(r)}.             (18)

The finite core remainder is the zero-branch-length core characteristic, whose normalized logarithm is 16log(1-a)+9log(1+a)+log A_core,theta. The displayed leading coefficient is independent of theta, uniformly for a fixed finite angular interval. For N=1, r=0 and C_G=0. For N>=2 it is strictly positive: Li_5(r)<=r zeta(5), whereas

    (15/16)(N-1)-r
                      =(N-1)(15N-1)/[16(N+1)]>0.        (19)

Thus the gauge determinant by itself repels short branches for N>=2.

The same comparison also verifies the proposed total coefficient. The full fermion cap of each physical pair has short-branch normalized log equal to twice the braces in (16), without the overall factor twelve. With the actual 24-pair energy coefficient -6/pi^2, the minimal gauge-plus-fermion sum is

    V_total,Cas = C_total(N)/delta^4+O(T^-4),
    C_total(N)=117/(32pi^2)
               {Li_5(r)-(15/16)(N-1)zeta(5)}<0
                                           for N>=2.   (20)

The arithmetic is explicit: gauge gives -27/32 times the bracket in (20), and the fermions give +144/32 times it. The negative total is a statement about this retained physical inventory, not an assumption that a fermion loop always wins in an arbitrary enlarged theory. It implies an unbounded short-branch Casimir direction in the stated minimal continuum model even when the Wilson angle is allowed to adjust.

## 6. Long branches and the nonuniform endpoint limit

At fixed p>0 and delta tending to infinity, b tends to zero. The limiting finite core kernel is

    L_infinity=4log(1-a)+9log(1+a)+12log(1+r a)
      +2log[1+F_infinity sin^2(theta)]
      +log[1+(8/5)F_infinity sin^2(theta)],

    F_infinity=1/[2sinh(pT)(sinh(pT)+N cosh(pT))].       (21)

It describes the core coupled to the terminal continuum. The leading nonlocal energy tends to the convergent integral of (21), of order T^-4. An actual local branch vacuum density has been subtracted in this Casimir statement and can separately give an energy growing as N delta.

The approach to this limit comes from momenta of order 1/delta. Let h be the number of unbroken root gauge directions: h=12 at theta=0,pi and h=9 for a fixed generic angle. The asymptotic finite-length correction to the logarithm is

    h log[1-exp(-2p delta)]
                 +(12N-h)log[1+exp(-2p delta)].          (22)

The uniform terminal channel has Neumann-like low-energy reflection in its h massless directions and Dirichlet-like reflection in the other 12-h directions; the 12(N-1) orthogonal channels are mixed-boundary towers. Equation (22) therefore also follows from the actual physical mode count.

Consequently

    V_G,Cas(T,delta,theta)=V_G,infinity(T,theta)
        +[9(180N-31h)zeta(5)/(2048pi^2)]delta^-4
        +o(delta^-4).                                   (23)

At either enhanced endpoint this coefficient is 27(15N-31)zeta(5)/(512pi^2). At a fixed generic angle it is 81(20N-31)zeta(5)/(2048pi^2). The limits theta approaching an enhanced endpoint and delta approaching infinity do not commute in this expansion: a small charged core scale must be resolved before treating its terminal reflection as Dirichlet-like. The full kernel (8) is required for such a joint limit.

For an exact check at N=1 and either enhanced endpoint,

    V_G,Cas = [639zeta(5)/(2048pi^2 T^4)]
                         -[27zeta(5)/(32pi^2(T+delta)^4)].
                                                               (24)

This follows directly from the four core Dirichlet, nine core mixed, and twelve length-(T+delta) allowed factors. It agrees with both limiting analyses.

For a joint gauge-plus-fermion large-length check at theta=0, the two full logarithms simplify further. Their common terminal/root logarithm has coefficient -39/(4pi^2), while the four core Dirichlet and nine core mixed gauge terms remain. After subtracting the delta-infinite value, the length-dependent integral is exactly

    Delta V_total(theta=0)=-39/(4pi^2) integral dp p^3
      {(N-1)log(1+b)+log[1-b R_G(p)]},
    R_G(p)=(r+a)/(1+r a)
                  =[N-tanh(pT)]/[N+tanh(pT)].            (24a)

Since log R_G=-2pT/N+O((pT)^3), its asymptotic expansion begins

    Delta V_total(theta=0)
      =117zeta(5)/(32pi^2)
        {(delta+T/N)^-4-(15/16)(N-1)delta^-4}
          +O(T^3 delta^-7).                              (24b)

In particular, for N=2 the leading coefficient is the positive number 117zeta(5)/(512pi^2) multiplying delta^-4. The common-length curvature is eventually positive. The approach is slow because this coefficient is the difference 1-15/16: its first relative energy correction is -32T/delta, and its first relative curvature correction is -48T/delta. Negative curvature at a moderate value such as delta/T=16 is therefore consistent with the asymptotic sign. A further registered large-length diagnostic must resolve this cancellation; the strict negative N=2 endpoint shape direction in section 8 remains present even if the restricted common-length curvature becomes positive.

There is also a rigorous finite-length bound. For u>=0,

    d/du artanh[tanh(u)/N]<=1/N,
    R_G(p)>=exp(-2pT/N).

Twice differentiating (24a), and using that q/(1-q)^2 increases with q in (0,1), proves

    V_total,delta,delta(theta=0)
      >=585zeta(5)/(8pi^2)
         {(delta+T/N)^-6-(15/16)(N-1)delta^-6}.           (24c)

For N=2 the right side is positive whenever delta/T is larger than (1/2)/[(16/15)^(1/6)-1]. In particular delta/T=64 satisfies the bound, since (129/128)^6<16/15. Thus positive restricted common-length curvature can be established analytically at finite length; it does not invalidate the independent negative shape mode.

## 7. Unequal branches and the gauge shape Hessian

Equal lengths are a slice of the physical length space unless an additional mechanism imposes equality as a hard constraint. For lengths delta_j, exact gauge elimination gives

    z=sum_j tanh(p delta_j),
    log D_G = core-only terms
              +12sum_j log cosh(p delta_j)
              +sum_(a=1)^12 log L_a,

    L_a=alpha_a+beta z,
    alpha_a=1+csch^2(pT)(1-lambda_a),
    beta=coth(pT).                                      (25)

Here lambda_a are the twelve eigenvalues of the root overlap matrix: nine ones, two 1-sin^2(theta)/2, and one 1-(4/5)sin^2(theta). In particular alpha_a>=1. Formula (25) retains the leaf caps. The subtracted Weyl term is proportional to sum delta_j and has zero second variation in the shape directions below; the vertex normalization depends on N, not on these lengths.

At equality delta_j=delta vary

    delta_j=delta+epsilon eta_j,
    sum_j eta_j=0,

where eta_j are dimensionless and epsilon has units of length. Put t=tanh(p delta), h_v=sech^2(p delta). The first variation of z vanishes, and

    z''=-2p^2 t h_v sum eta_j^2,
    [sum log cosh(p delta_j)]''=p^2 h_v sum eta_j^2.

Thus the exact full gauge logarithmic shape Hessian is

    (log Ghat)''=p^2 h_v sum eta_j^2
        sum_(a=1)^12
         [alpha_a+(N-2)t beta]/[alpha_a+Nt beta].         (26)

For N>=2 each ratio is positive and at most one. The gauge contribution supplies a positive shape stiffness by itself. No angular or leaf cap has been omitted in (26).

## 8. Independent total shape sign with the stated fermion inventory

This section explicitly combines (26) with the full fermion pair characteristic supplied for the same graph. At general z let x=sin^2(theta/2) and write

    D_F=(S+zC)^2+(1-z^2)x=A+2Bz+C_F z^2,
    A=S^2+x, B=SC, C_F=C^2-x.

The full pair logarithm includes 2sum_j log cosh(p delta_j). Its volume-preserving second variation at equality is

    (log Fhat)''=2p^2 h_v f_F sum eta_j^2,

    f_F=1-t(D_F,z/D_F)
       =[A+2B(N-1)t+C_F N(N-2)t^2]
                                    /[A+2BNt+C_F N^2t^2].
                                                               (27)

All A,B,C_F are positive for p>0. Subtracting (N-2)/N from this expression gives a positive numerator 2(A+NBt)/N. Hence f_F>=(N-2)/N for N>=2. Combining the actual coefficients 3/(16pi^2) for the gauge log and -6/pi^2 for the 24 fermion pairs gives the pointwise bound

    V_total,Cas'' integrand
       <=[(96-39N)/(4Npi^2)]p^5 sech^2(p delta)
                                                   sum eta_j^2.
                                                               (28)

It is strictly negative for every N>=3, at every theta, and every nonzero volume-preserving shape vector. Integrating gives the explicit bound

    V_total,Cas''
       <=[225(96-39N)zeta(5)/(128Npi^2 delta^6)]
                                                   sum eta_j^2<0,

using integral_0^infinity dv v^5 sech^2(v)=225zeta(5)/32.

For N=2 the same global bound is insufficient at generic angles, but the enhanced endpoints admit an exact comparison. At theta=0 all gauge ratios in (26) equal

    f_G=1/[1+2t coth(pT)],

and f_F=f_G. The full Hessian integrand is then -39p^5 h_v f_G/(4pi^2) times sum eta_j^2. At theta=pi, f_F=1/[1+2t tanh(pT)]>=f_G, so it is strictly negative there as well. No all-angle N=2 shape theorem is claimed from this argument.

Permutation symmetry makes the equal-length point stationary in these shape directions. It does not remove them from the variational domain. For N>=3 every point on the equal-length family is unstable in at least one such physical direction within this minimal determinant model, independently of whether its angular or common-length restriction appears stable. A hard equal-length constraint, or new restoring dynamics, is an additional physical input.

## 9. Local vacuum densities, tensions and limits of the conclusion

The complete renormalized vacuum energy is not just (10). In this flat fixed graph, the leading allowed local vacuum terms include

    V_local=Lambda_H T+N Lambda_G delta
                    +tau_short+tau_root(N)+N tau_leaf,   (29)

with coefficients determined by a matching/renormalization prescription. Local curvature terms, additional scalar backgrounds and dynamical metric terms require their own action and background; none is supplied by deleting the Weyl term of a free determinant. A common-trace kinetic restriction does not fix the finite vacuum densities or vertex tensions.

Accordingly an isolated stationary point of the subtracted Casimir function is not automatically a stationary point of the physical length potential. In particular, the large-delta behavior of the full potential depends on the finite branch density in (29). Reporting a unique length from the nonlocal determinant without fixing those local inputs would conceal independent action freedom.

Two negative conclusions are nevertheless stronger than that ambiguity. First, for N>=2 the negative delta^-4 term in the minimal gauge-plus-fermion sum dominates any finite terms affine in delta as delta tends to zero. Such densities and tensions cannot bound that continuum Casimir energy below. Second, identical branch densities have zero Hessian along the volume-preserving variations in sections 7-8, and finite fixed vertex/leaf tensions have none either. They therefore cannot remove the negative shape modes proved above.

These conclusions concern the stated continuum graph with its retained gauge and fermion inventory. Reaching a microscopic cutoff, resolving a vertex, adding new short-distance degrees of freedom or including omitted scalar/gravity operators can change the small-length physics and must be modeled explicitly. The result does not assert that an unspecified ultraviolet completion literally collapses to zero length. It shows that the present minimal branch mechanism, supplemented only by finite local vacuum densities and tensions, has not produced a stable full geometric vacuum or an unavoidable observable relation.
