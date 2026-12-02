# Independent review of the protected-parent Wilson vacuum calculation

9 September 2026. This review independently checks the new hard-weld gauge/fermion operator, its analytic angular obstruction and the registered numerical experiment. It does not rerun a parameter scan, import an old vacuum, or change an earlier action or result.

**Verdict: no blockers.** The strict endpoint-chord obstruction is correct, and the separate numerical validation closes the initial convergence-check omission. The theorem applies to all ten positive boundary kinetic lengths, every finite complex common bridge, arbitrary positive edge lengths and arbitrary real constant H-scalar masses on the two edges, for the stated homogeneous minimal gauge operator and 24 physical Dirac pairs. An interior angle cannot be a global minimum of this leading real Gaussian angular energy. This conclusion does not exclude an interior metastable local minimum above both endpoint energies.

## 1. Reviewed operator, reductions and multiplicities

The reviewed sources are the original vacuum REGISTRATION, MODEL, CHECKS and RESULT files, the GAUGE and FERMIONS analytic notes, and the protected-junction DOMAIN and propagation conventions. The separate VALIDATION_REGISTRATION and MASS_EXTENSION_REGISTRATION preserve the initial experiment while completing its numerical convergence and algebraic checks; their VALIDATION source and result are assessed below. The main report and programme-status summary were also read for scope.

The fermion matrix is assembled in the actual new domain: uniform short L and long R junction sources, independent fermion traces joined by the common scalar bridge, and mixed L-plus/R-minus far sources. Its eight rows include both physical junction equations and all far transfer conditions. In physical L/R variables the short junction complementary trace is minus R, whereas the long trace is L. The signs in `physical_pair_matrix` agree with these polarizations. The far matrices retain their caps before any elimination. The half-angle internal rotation is the Spin(5) spinor lift.

Eliminating the far traces gives the positive two-by-two responses S and L. With g=|lambda|^2, the reduced characteristic is det(S L_theta+g I), and its angular polynomial is

    D(x)=(1-x)A+xB,
    A=(s+ l+ +g)(s- l- +g),
    B=(s+ l- +g)(s- l+ +g),     x=sin^2(theta/2).

The cap determinant is independent of theta because the full uniform junction polarization commutes with internal transport. Cap cancellation is justified for an angular ratio at identical inputs; it is not an absolute vacuum-energy cancellation between distinct coefficient choices. The phase of the common bridge drops out of this specified quadratic Dirac determinant.

There are eight physical plus/minus pairs per family: three up, three down, one neutral and one charged-lepton pair. With three families the count is 24. A pair has one complete Dirac spectral product, including the massless L/R pair in its continuous zero-bridge counting limit. Its coefficient is -1/(4 pi^2) times the radial integral of the logarithmic characteristic. The code's total coefficient -24/(4 pi^2) is correct. Neither an extra Pauli-spin multiplier nor a Majorana/Nambu half is appropriate.

The independent 58-by-58 gauge matrix has one 25-dimensional common junction trace, a 21-dimensional short-far trace and a 12-dimensional long-far trace. The inclusions use the actual G_s and G subalgebras. The coordinate trace form reproduces 2 Tr on the SU(4) and Spin(5) spinor fundamental generators; in particular ||X_PS||^2=2/3 and ||T_R^3||^2=1. Its real determinant ratio agrees with

    (1+F_W sin^2 theta)^2 (1+F_Z sin^2 theta),
    F_W=1/[2 sinh^2(pT)], F_Z=4/[5 sinh^2(pT)], T=L_s+L_l.

The charged exponent two already counts two real gauge directions. The gauge/normal positive-spectrum pairing has h0-h1=8. Four tangential components, one complex ghost and the normal component therefore give (3/2) Tr log(A0+p^2) minus the angle-independent 4 log p^2. The resulting radial coefficient +3/(16 pi^2) is correct. No physical junction sigma or additional elementary Higgs determinant is present.

## 2. Independent proof of the endpoint-ratio envelope

Write P=s+ s- l+ l->0. For fixed positive responses,

    R(g)=B/A=[g^2+g(s+ l-+s- l+)+P]
                  /[g^2+g(s+ l++s- l-)+P].

The derivative has the sign of (B's linear coefficient minus A's linear coefficient)(P-g^2). The only nonconstant positive extremum is therefore g=sqrt(P), with R=1 at both limiting bridge values. At that extremum,

    sqrt(R)=(sqrt(s+ l-)+sqrt(s- l+))
                     /(sqrt(s+ l+)+sqrt(s- l-)).

For u=(1/2)log(s+/s-) and v=(1/2)log(l+/l-), this is cosh[(u-v)/2]/cosh[(u+v)/2]. Its largest value occurs at opposite signs and maximal admitted absolute u,v. The response condition numbers give |u|<=log coth(pL_s), |v|<=log coth(pL_l). Hyperbolic addition then yields the exact uniform envelope

    tanh^2(pT) <= R <= coth^2(pT).

The bound allows all inequivalent far supports to vary separately. It does not impose the equal short/long products used in the preliminary sign theorem, nor require all pairs to be identical.

The constant-mass extension in FERMIONS section 8 is also correct. Put omega=sqrt(p^2+M^2), a=cosh(omega L)+(M/omega)sinh(omega L), d=cosh(omega L)-(M/omega)sinh(omega L), t=(p/omega)sinh(omega L). For p>0, a,d,t are positive and ad-t^2=1. Direct application of the far source conditions to the transfer matrix [[a,it],[-it,d]] gives the stated four response fractions. As z=pk_F varies, both uniform-L responses lie in [t/d,a/t], and both uniform-R responses lie in [t/a,d/t]. Each interval has endpoint ratio ad/t^2=1+1/t^2.

Since sinh(qL)/q increases for q>0, t>=sinh(pL). Hence these ratios are at most coth^2(pL), for either sign of M. Adding the same positive pk_J to a pair of responses reduces its condition number. The preceding endpoint-ratio proof consequently applies unchanged for arbitrary real constant scalar M_s,M_l. The caps remain angle independent, the angular polynomial remains affine, and the pair count does not change. The equal-far-product sign numerator remains (ad-t^2)(z_a z_b-1)=z_a z_b-1. Nonconstant or internal-matrix mass structures are not established by this argument.

## 3. Independent audit of every barrier factor

Define J(R,x)=log(1-x+xR)-x log R. This is the nonnegative depression of the negative-log energy below its endpoint chord. Its derivative in R is x(1-x)(R-1)/[R(1-x+xR)], so the maximum on the envelope occurs at one of its endpoints.

The larger endpoint choice is exactly J(R_max,min{x,1-x}). To verify the orientation, put R_max=e^t and v=1-2x for x<=1/2. Then

    J(R_max,x)-J(R_max,1-x)
       =v t-2 atanh[v tanh(t/2)] >= 0.

The inequality is the convexity bound atanh(v a)<=v atanh(a) for 0<=v<=1 and 0<a<1. Inversion gives J(R^-1,x)=J(R,1-x).

For z=csch^2(pT), direct integration gives

    J(1+z,x)=x(1-x) integral_0^z t/[(1+xt)(1+t)] dt
             <=x(1-x)[z-log(1+z)].

The same symmetric bound therefore controls either endpoint orientation. Let h(c)=integral_0^infinity u^3 log(1+c csch^2 u) du for 0<=c<=1. Its positive series give h'(0)=3 zeta(3)/2 and h(1)=93 zeta(5)/64. The latter follows from log coth^2 u=4 sum over odd n of e^(-2nu)/n. Positivity permits termwise integration; all resulting integrals converge.

Thus the 24-pair depression is at most

    6 x(1-x)/[pi^2 T^4] * [3 zeta(3)/2-h(1)].

With r=x(1-x), the gauge contribution is

    3/[16 pi^2 T^4] * [2h(2r)+h(16r/5)].

Since h is concave and h(0)=0, h(c)>=c h(1) throughout the needed interval. The gauge lower bound is consequently 27 h(1) r/[20 pi^2 T^4]. Subtracting the maximum fermion depression gives

    V(x)-[(1-x)V(0)+xV(1)]
      >=x(1-x)/[pi^2 T^4] * [13671 zeta(5)/1280-9 zeta(3)]
      >6869 x(1-x)/[122880 pi^2 T^4] >0,  0<x<1.

All coefficients agree independently. In the last step zeta(5)>33/32 and zeta(3)<263/216 follow from positive terms and the decreasing-series integral tail. Exact common-denominator subtraction gives 6869/122880; no decimal zeta estimate is used.

Every interior point lies strictly above its endpoint chord, and the chord lies at or above the lower endpoint. This proves the absence of an interior global minimum. The proof is uniform over the twelve real fermion boundary coefficient coordinates and, by the transfer argument above, both real constant scalar masses. The homogeneous gauge densities may have any one common positive value because it cancels from the relative gauge determinant. The stated invariant-form normalization, minimal gauge domain and 24-pair field content remain essential premises.

There is also a useful endpoint-stability corollary. Let delta=V(1)-V(0) and B=[13671 zeta(5)/1280-9 zeta(3)]/(pi^2 T^4)>0. The ratio envelope bounds each endpoint logarithmic x derivative by csch^2(pT), whose p^3 integral converges, so the endpoint derivatives exist. Taking the endpoint limits of the chord inequality gives V_x(0)>=delta+B and V_x(1)<=delta-B. Consequently the lower-energy endpoint has theta curvature at least B/2>0. If the endpoint energies agree, both have that positive bound. In particular, both endpoints cannot be locally unstable simultaneously in this theorem's class. This is still not a restriction on possible higher-energy interior local minima.

## 4. Registered numerical experiment and its limits

The saved original RESULT records all fourteen common and 192 contrast cases, six endpoint-stability brackets, no required midpoint refinements, no detected interior local minima and no detected interior lowest point. The 27 independent full fermion matrix ratios differ from the reduction by at most 2.64e-15; the nine gauge matrix ratios differ by at most 2.26e-13. The three 80-digit reflection anchors, including infrared and ultraviolet momenta, agree at relative errors below 5.17e-16. These are numerical transcription controls, not proofs over continuous inputs.

The scalar implementation uses a cancellation-resistant reflection numerator for the exponentially small fermion slope. Its x derivatives include y'=4(1-2x), y''=-8 for y=4x(1-x). The theta curvature is x(1-x)V_xx at an interior stationary point, V_x(0)/2 at theta=0 and -V_x(1)/2 at theta=pi. These formulas and the endpoint sign conventions used in transition refinement are correct.

The code retains full transfer/Schur characteristics rather than truncating the normal-mode tower. Its saved absolute omitted angular-energy bounds are 4.88e-24 in the infrared and 6.31e-31 in the ultraviolet. The corresponding logarithmic and two-collar exponential estimates are valid. They do not bound floating arithmetic, quadrature discretization or differentiated curvatures. Those controls must remain separate.

The initial checker constructed order-64 and order-128 quadratures but entered their comparison/adaptive branch only if an interior candidate existed. With a negative search this left the originally required all-case convergence check incomplete. The separate frozen validation registration explicitly identifies and closes that omission without changing the original experiment. Its completed outputs are assessed in the following section.

The six reported b roots are local endpoint-stability thresholds, not equality-of-energy or thermodynamic transition points. The finite mesh and sign-bracket algorithm does not certify absence of all local minima or tangent stationary points. Accordingly, the numerical local-minimum finding remains a finite-search statement. The analytic endpoint-chord theorem supplies the stronger global conclusion independently.

## 5. Completed validation output assessment

The separate VALIDATION source and result were reviewed read-only. All 23 recorded controls pass: eight exact barrier-algebra transcriptions, five massive-transfer/response and massless-limit controls, four grouped numerical comparisons and six preserved-input checks. The code's symbolic derivatives are transcriptions; the positivity, monotonicity, allowed domains and integrability arguments are supplied by the written proof and the independent analysis above.

Every one of the 206 saved cases is compared with order 64, using the preserved order-128 result. The maximum discrepancy across the compared energies, endpoint curvatures and detected stationary data is 1.78e-15. Stationary counts and the lowest endpoints agree in every case. All six saved endpoint thresholds are re-evaluated; their largest displacement is 1.25e-14. These controls close the original negative-result convergence omission.

Eighteen independent adaptive integrals cover the three originally registered anchor inputs, at x=0,1/2,1 for energies and first x derivatives, including the omitted interval down to p=0. Their maximum difference from the panel rule is 8.27e-14. The four independent gauge-polylogarithm comparisons agree within 1.74e-17. The polylog formula follows by factoring 1+c csch^2 u into two conjugate exponential factors, with cos(alpha)=1-2c; its coefficient 9/[64 pi^2 T^4] after the gauge multiplicity is correct. Adaptive error estimates and ordinary floating convergence are not directed enclosures.

The mass-extension registration also names the massless limit. A separately named symbolic control was added to close that item explicitly, and the completed validation was rerun with unchanged numerical maxima. Independently, exact substitution gives a=d=c=cosh(pL), t=s=sinh(pL) at M=0, so both same-chirality response fractions become (s+zc)/(c+zs), and both opposite fractions become (c+zs)/(s+zc). These are precisely r and 1/r in the registered massless model. Their ranges reduce to [tanh(pL),coth(pL)]. The added control agrees with this direct identity; it does not introduce a massive numerical vacuum scan.

A direct hash audit against the saved validation metadata confirms all six listed input hashes and the validation-source hash. The original registration, model, checker and 206-case result are preserved. The optional figure was not produced because matplotlib was unavailable; the validation registration explicitly permits retaining numerical tables in that event. This does not affect either proof or numerical controls.

The main report's 75 theta=0 and 117 theta=pi selections among the 192 contrast cases, and its three displayed example rows, agree with the preserved result. The report and programme-status summary correctly distinguish the analytic global theorem, its constant-mass extension, the massless finite search, local endpoint thresholds, and the omitted coupled sectors. No necessary scope correction remains.

## 6. Physical scope

Both theta=0 and theta=pi are gauge enhancement endpoints. Their equal gauge energies do not make their complete matter spectra identical. At nonzero bridge the aligned chiral modes are lifted away from x=0, including at pi. For the matched far-product class, the independent fermion sign theorem selects pi as the strict global angular minimum when the bridge is nonzero. Arbitrary allowed far data can change the competition between the two endpoints; the barrier theorem does not select one universally.

The free gauge complex has four real physical Higgs tangent directions at an enhanced endpoint and one at a generic angle, with three generic directions eaten. Its actual Wilson kinetic norm is f^2=2/(L_s/rho_s5+L_l/rho_l5) in the specified generator normalization, hence 1.6 at the registered lengths and unit densities. Curvature divided by this tree norm is a static leading-order quantity, not a radiatively corrected physical pole.

No radion, gravity, old 312-scalar, PQ, extra elementary scalar or soft-link determinant is supplied by this calculation. The theorem concerns the leading real Gaussian angular energy of the fixed flat module. It does not establish a complete interacting coupled vacuum, an observed mass relation, global quantum anomaly cancellation, or absence of metastable local angular minima. No Gate 762 follows.
