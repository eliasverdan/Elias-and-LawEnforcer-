# Full-tower charged gauge contribution to photon matching

8 September 2026. New calculation in the selected S2, using the unchanged actual gauge arrays and corrected physical sigma form. Read with [normalization](PHYSICAL_GAUGE_NORMALIZATION_NEXT_2026-09-08.md), [the common regulator](QUANTUM_REGULATOR_NEXT_2026-09-08.md), and [the charged fermion calculation](PHOTON_FERMION_MATCHING_2026-09-08.md). No frozen engine or result is edited.

**[COND/THM] Result.** The charged gauge/sigma/ghost contribution to the background-photon two-point function at a stationary generic reference has an exact finite-matrix interval-determinant representation with no KK truncation. The momentum-subtracted function is UV finite at one loop. The minimal gauge/sigma block has the exact angular relative zero-momentum coefficient 7 log(sin²theta/sin²theta_ref)/(16pi²). That angular comparison and its derivative are not the full off-shell fixed-S2 scalar-photon effective vertex: the primitive Wilson selector contributes to the off-shell charged Hessian. Absolute Thomson matching, finite higher-derivative terms and the full coupled vacuum are not determined by this calculation.

## 1. Approximation and physical domain

Keep b constant, the actual coefficient target c*, aligned PQ sources, and a generic stationary Wilson reference theta*=1 with w*=cos(1) for the numerical instance. This is an explicit previously free reference input, not an observed fit. Other positive parameters not entering this minimal charged Hessian need not be assigned numerical values. For finite-momentum numbers set b=L0=1 in the existing units. Use the zero-temperature zero-base-Poisson-image/R4 local background-field coefficient; this is not silently the complete finite-T³ laboratory response. The [vacuum companion](PHOTON_VACUUM_MATCHING_2026-09-08.md) retains the separate finite-torus stress.

The photon generator commutes with the Wilson generator, preserves all boundary supports and lies in the actual sigma stabilizer. Its constant internal profile therefore gives D_mu d=d D_mu and no background F_mu r. Work in background Feynman gauge with the physical bulk L² norm and sigma volume. The charged vector Hessian has the Yang–Mills gyromagnetic term -2 ad(F_mu nu), the scalar/sigma operator is A1=d d†, and the ghost/internal scalar operator is A0=d†d. The corrected joint adjoint row, rather than independently zero sigma and normal values, is essential. Nonzero spectra pair. At a generic stationary reference the unpaired physical Wilson scalar and massless gauge kernels are electromagnetically neutral. No charged scalar is added on top of these partners.

The primitive selector has zero charged Hessian at its stationary target: its first derivative vanishes and a charged first variation of w is zero. The coefficient scalars, radion and conditional messenger are SM neutral. This calculation covers the one-loop minimal charged gauge determinant, together with its sigma and ghost partners. The fermion companion covers the other minimally charged determinants. Mixed graviton/photon and PQ-character/photon graphs, counterterm insertions, gauge-identity restoration beyond this block, and the full physical phase prescription remain outside this partial perturbative calculation. Background off-shell momentum coefficients can depend on the declared gauge/field convention and higher-derivative matching; no S-matrix observable is identified solely with them.

## 2. Spin weight and the momentum kernel

For one complex charge-q positive-mass vector, the vector determinant, two ghost charge components and paired Goldstone give three complex scalar orbital contributions, while the Yang–Mills spin vertex gives the additional paramagnetic term. Expanding the two Pauli vertices in Tr log and including the scalar seagull gives the transverse coefficient

    Z_g(Q²)-Z_g(0) = q²/(16pi²) integral_0^1 dx
       [8-3(1-2x)²] log[1+x(1-x)Q²/m_E²].                 (1)

The three scalar orbital terms have coefficient -3(1-2x)²; the spin term has coefficient +8. Thus the kernel is 5+12x(1-x), its integral is 7 and its x(1-x)-weighted integral is 37/30. This is not the incorrect replacement of the vector by three scalar determinants: that replacement loses the spin term and even changes the running sign. With d(e^-2)/dlog mu=b_gamma/(8pi²), a complex charge-q vector has b_gamma=7q². Its mass threshold is b_gamma log(m_E²/mu²)/(16pi²).

The ordinary low-energy photon mass-derivative relation and spin weights were checked against [Gillioz et al., Higgs Low-Energy Theorem, section 3](https://cds.cern.ch/record/1459027/files/arXiv:1206.7120.pdf); the bulk vector/extra-component/ghost separation is also explicit in [Pastor-Gutierrez and Yamada, equations 28 and 33–34](https://arxiv.org/html/2401.07908v2). Their circle measure is not used for this interval. Equation (1) follows here from the actual paired block and the stated background gauge; the algebraic spin-count checks are distinct from the domain argument.

## 3. Exact interval determinant

There are two complex charge-one short electroweak components and three long ones. The short SU4 leptoquarks add three complex charge-2/3 components with short Dirichlet-junction/Neumann-far spectrum; they are independent of theta. Diagonal colour and other neutral components have zero photon charge and do not contribute to this determinant. These charges follow from the primitive Q generator, not from the integer quotient labels.

Let ell_s=L0 b/4 and ell_l=L0 b. The densities 4/L0 and 1/L0 and the physical sigma B_g/L0² remain fixed as b varies. In units L0=1, the complex charged junction form B_c is four dimensional, positive rank three, with kernel the common weak charged direction. It is obtained by projection of the exact fourteen-dimensional allowed electroweak B_g, not by using the old normal action matrix as a Robin coefficient.

For each edge, the Euclidean on-shell action at its endpoints has Dirichlet-to-Neumann matrix

    rho_e [[p coth(p ell_e), -p csch(p ell_e)],
           [-p csch(p ell_e), p coth(p ell_e)]].            (2)

At p=0 each displayed entry tends to +/-rho_e/ell_e. Restrict the junction value to its four allowed charged complex components; retain the two short far values and two long far allowed values. The long far subspace is rotated by the actual Ad(exp(theta M45)). Add B_c at the junction. This defines the positive eight-complex-dimensional endpoint matrix H(p,theta,b) for p>=0 and generic theta. The [checker](PHOTON_GAUGE_MATCHING_2026-09-08_CHECKS.py) constructs the frames from the +1 eigenspaces of i ad Q and uses the published arrays, avoiding a guessed boundary continuity condition.

Gaussian elimination with fixed endpoint values leaves ordinary Dirichlet interval fluctuations. Their normalized determinant is sinh(p ell)/(p ell) per component. Integrating the allowed endpoint values with the same p-independent norm therefore proves

    L_EW(p)=log prod_n(1+p²/lambda_J,n)
      =2 log[sinh(p ell_s)/(p ell_s)]
       +3 log[sinh(p ell_l)/(p ell_l)]
       +log det H(p)-log det H(0).                         (3)

This can equally be proved by differentiating with respect to p²: both sides give the exact resolvent trace, and both vanish at zero. It is not a determinant of an eight-mode replacement for the interval: the Dirichlet factors and exact conormal map include every bulk mode. Endpoint constants and density normalization cancel in the ratio.

For the leptoquarks, product_n[1+p² ell_s²/((n+1/2)pi)²]=cosh(p ell_s). The full charge-weighted logarithm is

    L_g(p)=L_EW(p)+(4/3) log cosh(p ell_s).                 (4)

Insert L_g(sqrt(b x(1-x))Q_E) in (1) without a further q² sum. The factor sqrt(b) converts p_J to the physical Einstein momentum, since lambda_E=lambda_J/b. Neither the density nor B_g is rescaled with b. This produces the complete minimal charged gauge contribution in the declared background convention.

**Full-tower convergence.** The actual positive Robin form dominates the direct free Neumann form on its constrained domain. Relaxing that domain gives two short plus three long complex intervals, whose counting function is at most 5+(2ell_s+3ell_l)sqrt(E)/pi. Hence the ordered positive electroweak eigenvalues obey lambda_J,n >= pi²(n-5)²/(2ell_s+3ell_l)² for n>5. In particular,

    sum_(n>N) 1/lambda_E,n
       <= b(2ell_s+3ell_l)²/[pi²(N-5)],  N>5.              (5)

The leptoquark DN inverse-mass sum converges explicitly. The inequality log(1+u)<=u proves absolute convergence of (1), uniform on compact Euclidean momenta and positive gapped parameter charts. Its electroweak omitted-tower contribution is bounded by 37 Q_E²/(480pi²) times (5). We evaluate (3), so no such spectral truncation is actually made. Ordinary matrix/quadrature floating errors are separate from this analytic bound.

## 4. Exact angular threshold and the off-shell limitation

At p=0 eliminate the free short far values and the allowed long far values. The remaining junction action is B_c plus the projected long gradient form onto the one complex forbidden rotated long-far charged direction. It is a rank-one addition. Since B_c has rank three, its determinant is proportional to the squared projection of that direction onto ker B_c. The projection is proportional to sin(theta). All remaining Gaussian factors are theta independent. Thus

    det_rel A0,charged(theta)/A0,charged(theta_ref)
         = sin²(theta)/sin²(theta_ref),
    Delta Z_g^minimal(theta,theta_ref)
         =7/(16pi²) log[sin²(theta)/sin²(theta_ref)].        (6)

Local short-distance coefficients are theta independent in this minimal operator: the relative Wilson orientation is seen only through propagation between endpoints. Equivalently its large-positive-p determinant ratio tends to one exponentially. The zero-momentum relative determinant normalization in (6) is therefore fixed, not an undetermined angle-dependent constant in the characteristic equation. Independent real-coordinate evaluation gives sin^4 before taking the complex-pair square root. The three leptoquark towers cancel from the relative angular expression.

The ratio is independent of b, the fixed positive Robin coefficients and short length in this rank/kernel class. Its derivative within the minimal block is 7 cot(theta)/(8pi²). At theta=1 relative to pi/2 it gives Delta Z_g^minimal=-0.0153023638889503. It is not the required absolute shift approximately +5.23831 at b=1.

**[NEG] A fixed-action off-shell photon-scalar derivative needs more.** The S2 selector is proportional to (w-w*)². Along a constant transverse charged coset variation epsilon, w=cos(sqrt(theta²+epsilon²)) gives

    partial_epsilon² V|epsilon=0
      = -2 C (cos theta-w*) sin(theta)/theta,               (7)

where C>0 is its frame-dependent fixed coefficient. This vanishes at the stationary target, but its theta derivative there is 2 C sin²(theta)/theta, which does not vanish. Equation (7) is a second variation in the fixed presentation, not a claim that gauge-invariant w changes along an exact nonlinear gauge orbit. It illustrates the off-shell identity V_,IJ R^J=-V_,J R^J_,I. A coordinate change must retain the corresponding connection/Jacobian terms; silently discarding them is not a repair.

Consequently (6) is the minimal gauge/sigma determinant contribution, or a comparison across explicitly supplied stationary reference choices. Its derivative is not the full photon-Wilson vertex of one fixed S2 action. In particular, adding the exact fermion angular derivative to it does not complete the full fixed-action scalar-photon matching. Primitive selector insertions, normalized scalar mixing and counterterms must also be included. The momentum response (1)–(4) at the stationary theta*=1 reference has no such omitted charged selector Hessian at that point.

## 5. Numerical response and what remains physical input

At theta*=1,b=L0=1, the exact determinant plus 64-node Gauss integration gives:

| Q_E L0 | Z_g(Q_E²)-Z_g(0) |
|---|---:|
| 0.01 | 0.00000566858008431 |
| 0.1 | 0.000564132011512 |
| 0.5 | 0.0127295189932 |
| 1 | 0.0409496799610 |

The 32/64-node differences are below 2e-16 in this example. The analytic p² jet of the exact endpoint matrix gives the complete charge-weighted inverse squared Einstein mass sum 7.25829837641637 L0² and dZ_g/dQ_E² at zero approximately 0.0566885774186 L0². The derivative uses d[p coth(p ell)]/d(p²)=ell/3 and d[p csch(p ell)]/d(p²)=-ell/6, plus the Dirichlet factors in (3). A finite-difference radius diagnostic at fixed Q_E, physical densities/B and theta is recorded separately; it is not inferred from the vanishing radius derivative of the angular relative threshold.

These are floating diagnostics, not directed quadrature certificates. The smallest charged mass is positive for generic theta; enhancement endpoints are excluded and their newly massless fields require a different low-energy subtraction. Thirteen checks cover the actual charged frames, B rank/Hermiticity, photon/Wilson commutation, sine determinant ratio, positive products, spin weights, analytic low-momentum jet and numerical convergence. Independent checks use real charged coordinates.

No empirical input was fitted. Momentum subtraction removes the constant F² counterterm; finite higher-derivative photon operators can still add analytic momentum terms and must be matched in a complete EFT. The finite relative minimal angular determinant also does not exclude independently allowed Wilson-dependent finite F² matching functions. The calculation fixes one loop contribution with a declared prescription, not those independent physical choices. A common regulator is useful precisely because its local terms can be assigned consistently; auxiliary covariance does not determine their finite values or all-sector BRST restoration.

The next assembly is the sum with the actual corrected physical fermion product at the same stationary reference, plus the separately retained vacuum/profile variations and quantum matching coefficients. The user-required absolute electromagnetic normalization and coupled vacuum equations still cannot be replaced by a reference-subtracted curve.
