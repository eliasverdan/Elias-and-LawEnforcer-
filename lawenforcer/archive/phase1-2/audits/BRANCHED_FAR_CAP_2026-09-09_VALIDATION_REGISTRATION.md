# Branched far cap: supplemental validation registration

The original 35 grid cases and 18 endpoint-balance diagnostics have been evaluated and saved. None returned an interior lowest point. This supplement is registered before its additional numerical evaluations. It does not replace the original result.

1. Compare the full (4N+2)-dimensional physical fermion amplitude matrix against the entire characteristic, for N in {1,2,3,4}, p in {.03,.4,1.7}, delta in {.08,.4}, and theta in {0,.7,pi}. Check absolute log determinants, retaining all branch caps, with tolerance 2e-10. Also compare the exact N=1 complete-interval identity and correlated gauge response identity.
2. Check the positive spectral expansion against the exact response with 10,000 poles and an analytic positive remainder bound, for N in {1,2,4}, delta in {.1,.4}, p in {.1,1,4}. The finite sum is not expected to equal the exact tower.
3. Independently integrate energies and first x derivatives with scipy adaptive quadrature on [0,infinity), tolerance 2e-11 per scalar integral, for N in {2,4,64} at the order-128 equal-endpoint diagnostic lengths, x in {0,.25,.5,.75,1}. Compare with order-128 panel quadrature to absolute tolerance 2e-9. Inspect quadrature warnings. Compare all six diagnostic lengths and lowest energies between orders 64 and 128.
4. Verify the sufficient symmetric region at its boundary delta/T=1/(16N), N in {1,2,4,16,64}, against the proven lower bound on the dimensionless integral controlling V_F'(1). This is a consistency check of an analytic theorem, not its proof.
5. At the six endpoint-balance geometries, record the midpoint split V_F, V_G, total V and stationary-point types to quantify why fermion convexity does not produce a broken total vacuum. Do not introduce or fit a gauge multiplier.

The analytic symmetric-region proof uses z<=u/16 for u=pT and N delta/T<=1/16. Its positive contribution is at least 15/[68 cosh^2(1)], while its entire possible negative tail is at most exp(-32)(2*16^3+3*16^2+3*16+3/2)/(1-exp(-32))^2. A weaker entirely rational lower bound is 61423/1114112>0. The actual branched gauge potential is nonnegative and vanishes at both endpoints, so a strictly decreasing fermion potential makes pi the strict global angular minimum throughout this region.

Independent agent gauge full-matrix checks will be reported separately. Full quantum anomaly completion, radiative closure, and joint length stabilization are outside this numerical validation.
