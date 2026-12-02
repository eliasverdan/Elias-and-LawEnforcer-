# Absolute branched vacuum: registration before numerical evaluation

Date: 2026-09-09. New unnumbered calculation; historical angular outputs remain unchanged.

## Fixed model and subtraction

Use the previously declared massless H core (T=1.25), N G terminal branches, common canonical metric, selected-source unit Kirchhoff incidence, 24 fermion angular pairs and the full gauge/normal/ghost complex. Restore all length-dependent determinant caps. Remove the high-momentum bulk Weyl exponential and momentum/vertex-local normalization to define a finite nonlocal Casimir functional. Keep the allowed renormalized local energy epsilon_H T+epsilon_G sum_j delta_j+tau explicitly unspecified. No local coefficient is assigned a fitted value and the subtraction is not a physical determination of those coefficients.

For equal branch length delta, define u=pT, q=exp(-2u), b=exp(-2p delta), t=(N-1)/(N+1), r=(t-b)/(1-t b), w=q r. The proposed decomposition is

    V_nonlocal=A_N/delta^4+V_remainder(T,delta,x),
    A_N=117/(32pi^2)[Li_5(t)-(15/16)(N-1)zeta(5)],
    L_F,remainder=log[1+2(1-2x)w+w^2],
    L_G,remainder=4log(1-q)+9log(1+q)+12log(1+w)
       +2log(1+4x(1-x)F_W)+log(1+4x(1-x)(8/5)F_W),
    F_W=(q-w)/[(1-q)(1+w)].

The integral weights are -6/pi^2 for L_F and 3/(16pi^2) for L_G, with measure p^3 dp. Exact branch-only subtraction allows the remainder to be integrated on the core momentum scale even for short branches. The decomposition, full determinant normalization and short-length coefficient are under independent analytic audit.

## Registered numerical work

1. Evaluate the absolute energy, common-length first/second derivatives and antisymmetric branch-shape stiffness for N in {2,3,4,8}, delta/T in {1/16,1/4,1,4,16}, and theta in {0,pi/2,pi}: 60 fixed backgrounds. Derivatives use analytic momentum kernels. These off-shell backgrounds are not 60 candidate stationary vacua. Report the implied epsilon_G=-V_delta/N only as a local stationarity requirement, not a selected matching coefficient. At symmetric endpoints, the mixed angle/common-length derivative vanishes; positive curvature in both coordinates is only a restricted stability test before branch-shape modes are included.
2. For N in {2,4,8}, delta/T in {1/32,1/64,1/128}, theta in {0,pi/2,pi}, verify delta^4 V_nonlocal approaches A_N. No finite scan is used as proof of collapse.
3. Verify the N=1 full-interval fermion identity and the q->0 terminal-star factor; compare normalized full gauge and fermion determinants with the decomposition at N in {1,2,4}, p in {.05,.5,2}, delta/T in {.1,1}, theta in {0,.7,pi}. Keep absolute caps in comparisons. Recover the previous relative angular potential at the direct-integration anchors below.
4. Independently compare the subtracted decomposition with direct adaptive integration of the complete normalized log determinant, at N in {2,4}, delta/T in {.25,1,4}, theta in {0,.7,pi}. Compare energies to 2e-8 absolute plus 2e-9 relative; record integration warnings. Use an exact analytic branch coefficient plus core-scaled panel Gauss-Legendre quadrature, order 96, for the production remainder; repeat selected anchors at order 192.
5. Check analytic common-length derivatives against symmetric five-point finite differences at N in {2,4}, delta/T in {.25,1,4}, theta in {0,.7,pi}, step delta*1e-3 and half that step. Compare first derivatives to relative/absolute normalized tolerance 2e-6, second derivatives to 2e-4. Normalize derivative errors after multiplication by delta^(4+derivative order), against the larger of one and the scaled analytic magnitude. For N=2,4 at delta/T in {.25,1,4}, theta in {0,.7,pi}, check the shape coefficient using unequal lengths delta+e and delta-e with e=delta*1e-3 and its half, tolerance 2e-4 in the same dimensionless curvature normalization. All other branch lengths remain delta, so total length and local bulk energy remain fixed. Forming finite differences inside a common quadrature is allowed to avoid subtracting independently integrated constant terms.

## Exact questions and claim limits

The analytic short-length coefficient is negative for every finite N>=2, since Li_5(t)<=t zeta(5)<(15/16)(N-1)zeta(5). The intended theorem is continuum collapse at fixed positive T, uniform in angle, unaffected by finite flat-graph bulk densities and fixed tensions. It is not a statement about a resolved ultraviolet geometry, nor by itself an exclusion of metastable finite-length extrema.

For equal lengths but freely variable branch shapes, the proposed analytic stiffness test has negative shape curvature for N>=3 at every angle, and for N=2 at the symmetric endpoints. This is independently audited before promotion. A branch-permutation symmetry does not forbid its symmetry-breaking perturbations; a hard equality constraint would be an additional physical assumption.

No global metric completion, gravitational Einstein-frame potential or positive radion kinetic metric is imported silently. The primary variational statements are made at fixed four-dimensional background metric and fixed T. A negative second variation in a positive-norm admitted shape direction obstructs a local minimum in that fixed-background problem. Any extension to a dynamical metric must specify its norm, gravitational action and matching data.
