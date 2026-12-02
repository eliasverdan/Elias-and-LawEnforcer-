# Exact finite-sector potential in a compact Euclidean spectral benchmark

10 September 2026. New bounded benchmark requested for rebuilding the spectral dynamics. This note changes no historical model. It evaluates an ordinary positive heat spectral action before truncation. Statements about minima refer to the specified external metric/frame unless explicitly stated otherwise. No numerical vacuum scan or historical executable is used.

**Result.** In the factorized benchmark, the exact bosonic heat action decreases under an allowed common scaling of any nonzero finite Dirac matrix. It therefore has no finite nonzero stationary point along that direction. The crossed composite Majorana block additionally prefers equal rank two to rank one at fixed norm on a fixed external background. A nonzero minimum of the quartic heat truncation can be an artifact at finite-operator masses of order the cutoff. None of these claims excludes an interacting quantum theory, a constrained finite-field space, or a potential after including gravity and other contributions. Holding a non-scaling Yukawa block fixed can even produce a finite minimum in a restricted Majorana direction; an explicit example is given below.

## 1. Precisely defined operator and trace

Let X be flat Euclidean R4, interpreted through an action density per unit proper four-volume. Let K be a compact spin manifold without boundary, with a self-adjoint Dirac operator D_K for a fixed reference metric. Scale its metric by R², so its Dirac operator is R^-1 D_K. A round S3 is one possible K; compactness alone is sufficient for the finite-sector arguments.

Let H_F be a finite-dimensional positive Hilbert space with grading gamma_F and a self-adjoint finite operator Phi satisfying

    gamma_F² = 1,     {gamma_F,Phi}=0.

The field Phi is constant on X and K in this potential calculation. Define

    Q = R^-1 D_K tensor gamma_F + 1 tensor Phi,
    D = D_X tensor 1 + gamma_X tensor Q.

The product tensor domains give a self-adjoint Euclidean operator, and the stated anticommutators give exactly

    D² = D_X² + R^-2 D_K² + Phi².

This is an additional compact, positive physical benchmark; it is not the original noncompact indefinite Lorentz-metric fibre. Compact K, its scale R, the finite carrier, the product operator, a fixed cutoff Lambda and the profile f(z)=exp(-z) are declared data. The trace below is the ordinary positive Hilbert trace, including the specified finite multiplicities. The grading is not inserted in the trace; an index/supertrace would be a different functional.

With positive overall normalization C, the exact bosonic action is S_B=C Tr exp(-D²/Lambda²). Since

    integral d4p/(2 pi)^4 exp(-p²/Lambda²) = Lambda^4/(16 pi²)

and a four-component spacetime Dirac spinor has rank four, its density is

    U_J(R,Phi) = A(R) h(Phi),
    A(R) = C Lambda^4/(4 pi²) H_K(R),
    H_K(R) = Tr_K exp[-D_K²/(Lambda R)²],
    h(Phi) = tr_F exp(-Phi²/Lambda²).                     (1)

All factors are finite and positive for R>0. There is no heat-order truncation in (1). The subscript J records the chosen external metric; it is not yet an Einstein-frame potential.

## 2. Exact monotonicity under an allowed finite-operator scaling

For Phi(t)=t Phi_0,

    d U_J/dt = -(2t A(R)/Lambda²)
               tr_F[Phi_0² exp(-t² Phi_0²/Lambda²)].       (2)

For t>0 this is strictly negative whenever Phi_0 is nonzero. Thus no finite nonzero point can be stationary if this scaling is an admissible field direction. This is a statement about this positive bosonic action alone. It does not assume that every family of finite Dirac operators admits such a scaling.

On a pure composite Majorana branch Phi(s Delta_0)=s² Phi(Delta_0), the derivative becomes

    d U_J/ds = -(4s³ A(R)/Lambda²)
       tr_F[Phi(Delta_0)² exp(-s^4 Phi(Delta_0)²/Lambda²)], (3)

again strictly negative for s>0 when the block is nonzero. The zero configuration has a descending quartic direction in the fundamental Delta amplitude in this pure branch; it is not made stable merely because the first quadratic variation vanishes.

There is also a direct application to the historical finite scalar parametrization, conditional on retaining its unrestricted field coordinates. Its Dirac block Y is linear in the bidoublet field, while its Majorana block M is quadratic in Delta. The weighted field path

    phi -> t phi,       Delta -> sqrt(t) Delta

therefore scales the entire finite operator by t, with fixed Yukawa/Majorana coefficient matrices. In the transferred parametrization with an additional Sigma, hold Sigma fixed. The corresponding simultaneous direction rules out a finite nonzero joint stationary point of (1), even when varying Delta alone would not obey (2). A non-scaling fixed mass block, constraint, or extra term invalidates this particular inference and must be retained explicitly. [Historical linear and composite insertions](<<repo>/scripts/410_inner_fluctuation_scalar_sector.py:161>).

For completeness, (1) also gives dH_K/dR>0 if D_K has any nonzero eigenvalue. Thus this fixed-flat-background bare action has no stationary point in the independent R direction either. The radius and frame implications require the accompanying gravity analysis; this observation is not a general Lorentzian vacuum theorem.

## 3. The actual crossed Majorana block

Use the historical crossed contraction, rather than replacing it by a rank-one outer product at arbitrary Delta. For Delta a complex 2-by-4 matrix, define

    K(Delta)_(aI,bJ) = Delta_(aJ) Delta_(bI),
    M(Delta) = K(Delta) tensor B.                         (4)

B is a fixed Majorana family coefficient matrix. It includes the dimensional normalization needed to make M a mass operator. This note does not identify unnormalized finite fluctuation coordinates with canonically normalized four-dimensional scalar fields. Let mu_j be the singular values of B and N_f its dimension. The physical dimension of mu_j depends on that coordinate convention, while every exponent below is dimensionless.

Let a,b>=0 be the two singular values of Delta and write

    x=a²,       y=b²,       r=x+y.

Unitary changes of Delta's two index spaces act by unitary congruence on K, preserving its singular values. In singular-value coordinates, the only nonzero 4-by-4 part has diagonal entries a²,b² and an off-diagonal pair ab. Consequently

    spec(K†K) = {x², y², xy, xy, 0,0,0,0}.              (5)

In particular Tr(K†K)=r² and Tr[(K†K)²]=(x²+y²)². This recovers the historical polynomial trace identities while retaining the exact exponential. [Crossed contraction and its distinction from the naive outer product](<<repo>/scripts/410_inner_fluctuation_scalar_sector.py:167>).

## 4. Full finite-Dirac doubling and the exact Delta potential

The historical finite assembly has four blocks of dimension d=8N_f:

    Phi(Y,M) = [ 0   Y†   0    0  ]
               [ Y    0   0    M  ]
               [ 0    0   0   Y^T ]
               [ 0   M†  Ybar  0  ].                    (6)

It anticommutes with diag(1,-1,-1,1). Equation (6) is the finite matrix whose ordinary heat trace is evaluated; its charge-conjugate doubling must not subsequently be confused with the number of independent physical fermions in a loop. [Actual four-block matrix](<<repo>/scripts/423_quadratic_degeneracy_pattern.py:391>).

On the pure Majorana slice Y=0, two d-dimensional blocks are zero and the other two have squared spectra MM† and M†M. Set c_j=mu_j²/Lambda². The exact finite trace is

    h_Delta(x,y) = 24 N_f
        + 2 sum_j [exp(-c_j x²) + exp(-c_j y²)
                     + 2 exp(-c_j xy)].                 (7)

At Delta=0 this is 32N_f=dim H_F, as required. The factor two in front of the nontrivial trace is the Majorana-block doubling in (6). Formula (7) is valid with zero family singular values too; strict comparisons require at least one nonzero mu_j.

## 5. Exact fixed-norm orientation: rank two is preferred in U_J

For fixed r>0, the four nonnegative numbers x²,y²,xy,xy sum to r². Since z -> exp(-c z) is strictly convex for c>0, Jensen's inequality gives

    exp(-c x²)+exp(-c y²)+2exp(-c xy)
        >= 4 exp(-c r²/4),                              (8)

with equality precisely at x=y=r/2. Hence equal rank two minimizes (7) on the fixed-norm slice, while rank one has strictly larger U_J.

The difference has a useful exact factorization. With t_j=exp(-c_j r²/4),

    h_rank2 - h_rank1
      = 2 sum_j (4t_j - 3 - t_j^4)
      = -2 sum_j (1-t_j)²(t_j²+2t_j+3) < 0.             (9)

Rank one also has a local descending orientation direction. Take y=epsilon² and x=r-epsilon², preserving the norm. Then

    h_Delta - h_rank1
       = 4r sum_j c_j [exp(-c_j r²)-1] epsilon²
         + O(epsilon^4),                                (10)

whose quadratic coefficient is negative when any mu_j is nonzero. Thus on this pure branch the rank-one configuration is neither radially stationary nor an orientation minimum of the exact fixed-background bare action.

This is not a frame-independent claim about the physical vacuum. If metric elimination or an Einstein-frame transformation changes the effective potential by a scalar-dependent factor, the orientation force can reverse. For example U_E=M_*^4 U_J/F_grav² when F_grav is the Jordan-frame coefficient of the Einstein term. If F_grav carries the same h_Delta factor, U_E is proportional to 1/h_Delta at fixed R. One must use the complete action in the chosen physical frame and solve the joint equations; (8) must not be promoted to that different problem.

## 6. A quartic truncation can invent a minimum

The exact scalar factor has expansion

    h(Phi) = dim H_F - tr(Phi²)/Lambda²
                       + tr(Phi^4)/(2Lambda^4) + ... .   (11)

For one nonzero eigenvalue magnitude, the truncated expression 1-z+z²/2 has a minimum at z=1, while exp(-z) decreases for every z>=0. The stationary point is absent from the exact function.

More generally, along Phi=tPhi_0 the nonzero stationary point of the quartic truncation obeys

    t² = Lambda² tr(Phi_0²)/tr(Phi_0^4).                 (12)

At this point the weighted mean of the dimensionless eigenvalues t² lambda_j(Phi_0)²/Lambda², with weights proportional to lambda_j(Phi_0)², is exactly one. At least one is therefore >=1. The putative minimum is never in a parametrically uniform regime where every finite mass squared is much smaller than Lambda². Equation (2) proves its absence from the exact benchmark, independently of any error estimate for the truncation.

This exposes a concrete failure mode of using a finite heat polynomial as a global potential. It does not imply that every low-energy spectral-action truncation, every constrained scalar minimum, or every other cutoff profile is invalid.

## 7. Why fixed non-scaling backgrounds matter

The derivative of tr exp[-Phi(s)²/Lambda²] for a general path is

    -(1/Lambda²) tr[{Phi,Phi'} exp(-Phi²/Lambda²)].        (13)

The anticommutator need not be positive. There is no general monotonicity in a selected block once other noncommuting blocks are held fixed.

An explicit example uses (6) with one-dimensional blocks, Y/Lambda=y>0 and M/Lambda=m>=0. Its eigenvalues are plus/minus q_+ and plus/minus q_-, where

    q_± = [sqrt(m²+4y²) ± m]/2,
    h_y(m) = 2 exp(-q_+²) + 2 exp(-q_-²).               (14)

Near m=0,

    h_y(m)=4exp(-y²)+2exp(-y²)(y²-1)m²+O(m^4).

As m tends to infinity,

    h_y(m)=2-2y^4/m²+O(m^-4)+exponentially small terms.

For 0<y<1, the function initially decreases and eventually approaches 2 from below with positive derivative. It therefore attains a minimum at a finite positive m. This is a restricted one-parameter minimum with Y fixed. It is not a full PS rank-one vacuum or a joint scalar/gravity stability result. If both Y and M can scale together, (2) gives a descending joint direction and removes that conclusion. The example prevents extending the pure-Majorana no-minimum argument to arbitrary fixed backgrounds by assertion.

## 8. Physical interpretation and the next decision

The chosen positive heat spectral action is a bosonic functional, not the effective action obtained by integrating out physical fermions. A fermion contribution involves a log determinant with Grassmann sign and the actual physical Weyl/Dirac/Majorana multiplicities. In a specified Dirac realization its parity-even part is conventionally -1/2 Tr_phys log(D†D), before the regulator, subtraction and finite matching are fixed; a Majorana Pfaffian has an additional factor one-half. The finite doubling in (6) is not permission to double those physical loops.

Fermion, gauge and scalar loops, independently justified local terms, constraints, a field-dependent cutoff/profile, or a non-factorizing operator can alter (1). They require one consistently specified action, regulator, field inventory and matching prescription. Calling the resulting contribution a spectral determinant does not make it identical to the positive heat action used here.

Gravity also matters. The fixed-flat-background U_J is not sufficient to certify a Lorentzian vacuum or a positive physical scalar norm. The effective Einstein coefficient, radius/finite-field kinetic matrix, constraints and the full potential in the chosen frame must be computed together. The original indefinite metric fibre does not inherit this compact positive benchmark automatically.

The concrete conclusion for rebuilding is therefore narrow but useful: the simplest untruncated positive product heat action does not supply the desired finite nonzero scalar vacuum through its bare finite-sector polynomial. In its pure crossed Majorana slice the fixed-norm rank-one obstruction survives exactly, while the polynomial radial minimum does not. An additional physical mechanism must be specified before seeking a jointly stable scale and breaking vacuum. The next step should state that mechanism and test its actual joint equations, rather than retain the quartic minimum while ignoring the exact action from which it was truncated.

## 9. Verification scope

Equations (1)–(14) follow by product factorization, finite spectral calculus, the four-block matrix (6), singular-value reduction and convexity. The dimension check h(0)=32N_f and both limiting rank counts are explicit. The fixed-Y example is analytic and uses no fitted masses. Source anchors refer only to the historical matrix definitions; no old potential, spectrum or numerical result is modified or re-run.
