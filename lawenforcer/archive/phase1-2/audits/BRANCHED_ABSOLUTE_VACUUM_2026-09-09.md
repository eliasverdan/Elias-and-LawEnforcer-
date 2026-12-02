# Absolute vacuum of the branched module: collapse and shape instability

9 September 2026. Continuation of the metric-bundle common-origin programme. New unnumbered analysis; previous angular calculations and historical gates are unchanged.

**The complete length calculation gives a stronger obstruction than an unspecified matching coefficient.** After restoring the branch determinants, the minimal massless continuum graph has a negative short-length Casimir divergence for every N>=2. Finite bulk vacuum densities and fixed vertex tensions cannot produce a finite global minimum. Equal-length configurations also have a negative volume-preserving shape direction for N>=3 at every Wilson angle, and for N=2 at both symmetric endpoints.

We can fix unit junction transmission within a precise isometric source-incidence principle. Granting that restriction does not fix the vacuum problem: the retained field inventory destabilizes the branch geometry. The next physical completion must supply actual restoring dynamics or a restricted geometry domain, together with its matching spectrum.

## 1. The junction rule can be fixed within a definite metric restriction

At the physical G root, use the already selected Hermitian source fibre

    V=P_plus R_L direct-sum P_minus R_R.

Require every incident selected trace to be the image of the same source under an isometry of the inherited internal metric. Include no additional vertex Hilbert-space coordinate or contact operator. The complementary domain is the variational adjoint of this incidence domain. In common frames the result is exactly

    P_plus:  L_j=L_core,     R_core=sum_j R_j;
    P_minus: R_j=R_core,     L_core=sum_j L_j.

An otherwise allowed weighted transmission L_j=alpha_j L_core has |alpha_j|=1 under this isometry condition. Tree frame phases introduce no independent cycle holonomy. The rule is self-adjoint in the positive sum of edge norms and covariant under the actual G and common family U(3).

This is a substantive **parent-domain axiom**, not a derivation from gauge symmetry alone. Generic Hodge-Dirac factorization and branch permutation symmetry permit nonunit transmission magnitudes. Ordinary continuity of a full physical spinor is also different from continuity of this selected source fibre. A smooth H-charged spinor junction, with its transverse spectrum and H-to-G reduction, has not been constructed.

The [parent audit](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_PARENT.md) provides the precise restriction, the remaining alternatives and primary references. In particular, [Exner and Post's first-order thin-graph result](https://arxiv.org/abs/2502.19904) supplies a Kirchhoff limit for a functions/one-forms system; it does not establish the required physical-spinor limit. The distinction prevents an operator analogy from being promoted into a microscopic derivation.

## 2. What an absolute calculation must retain

The previous angular difference canceled every angle-independent cap at fixed geometry. Those caps include physical antisymmetric branch towers. They depend on branch lengths and must be restored before differentiating a length.

The finite nonlocal functional is defined here by subtracting the high-momentum bulk Weyl exponential and local normalization from the **complete** spectral determinants. The renormalized energy is still

    V_ren=V_nonlocal(T,{delta_j},theta)
          +epsilon_H T+epsilon_G sum_j delta_j+tau.

For identical branches tau abbreviates the short, root and leaf tensions at fixed N. No epsilon or tension is set to zero or assigned a fitted physical value. The subtraction identifies a computable nonlocal part; it does not determine the finite local coefficients. This is the distinction between spectral vacuum calculations and their local matching, also present in [Harrison and Kirsten's graph vacuum-energy analysis](https://arxiv.org/abs/1201.3754).

Even a universal microscopic bulk density would require the complete H/G breaking spectrum to determine threshold differences. A common gauge trace fixes a kinetic tensor, not the coefficient of the identity operator in the action. Crucially, the obstructions below persist for **every finite value** of the displayed flat-graph local coefficients, so leaving them unspecified does not prevent a definite conclusion about this minimal module.

All variational statements below hold at fixed four-dimensional background metric and fixed positive T. A full gravitational action, an Einstein-frame radion potential and a positive metric on all geometric fluctuations are not silently imported.

## 3. Complete normalized determinants and a useful exact decomposition

For equal branch length delta define

    q=exp(-2pT), b=exp(-2p delta), t=(N-1)/(N+1),
    r=(t-b)/(1-t b), w=q r, x=sin^2(theta/2),
    B=(N-1)log(1+b)+log(1-t b),
    F_W=(q-w)/[(1-q)(1+w)], F_Z=(8/5)F_W.

The fully normalized fermion characteristic per internal pair has logarithm

    L_F=2B+log[1+2(1-2x)w+w^2].

Its removed high-p asymptotic was

    (N+1)^2 2^(-2N-2) exp[2p(T+N delta)].

This retains all 2(N-1) orthogonal-branch factors before subtraction. The angular multiplicity remains 24 pairs. It is not multiplied by N.

The complete gauge logarithm is

    L_G=12B+4log(1-q)+9log(1+q)+12log(1+w)
        +2log[1+4x(1-x)F_W]+log[1+4x(1-x)F_Z].

Before normalization the degree-zero characteristic is proportional to

    p^8 sinh(pT)^4 cosh(pT)^9
    [sinh(pT)cosh(p delta)+N cosh(pT)sinh(p delta)]^12
    cosh(p delta)^[12(N-1)] times the angular factors.

Its exponential has total length weight 25T+12N delta. The gauge, normal and ghost complex retains index eight and the real Gaussian weight 3/2. The remaining index logarithm is geometry independent in this fixed-background subtraction. It is not an extra branch force.

Consequently

    V_nonlocal=integral_0^infinity dp p^3
                  [-(6/pi^2)L_F+(3/(16pi^2))L_G].

The B part integrates exactly. With Li_5 denoting the polylogarithm,

    V_nonlocal=A_N/delta^4+V_remainder,
    A_N=117/(32pi^2) [Li_5(t)-(15/16)(N-1)zeta(5)].

All remaining momentum dependence involves exp(-2pT), with an integrable bound at fixed T, uniformly in theta and positive delta. Thus V_remainder=O(T^-4) as delta shrinks. Numerically this decomposition avoids losing the short-branch energy above a fixed momentum cutoff: the entire delta^-4 term is integrated analytically, while the remainder is evaluated on the core scale.

See the [fermion derivation](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_FERMIONS.md) and [gauge derivation](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_GAUGE.md) for full caps, unequal lengths, derivatives and asymptotics.

## 4. Exact global collapse, including a fixed-total-length test

For every N>=2,

    Li_5(t)<=t zeta(5),
    t-(15/16)(N-1)=(N-1)[1/(N+1)-15/16]<0.

Therefore A_N<0 and

    V_ren(T,delta,theta) -> -infinity as delta -> 0,

for any fixed angle, fixed positive T and finite epsilon/tau. The leading term is angle independent. The gauge sector is repulsive in this limit, but the full fermion contribution is larger and negative:

    A_F=(144/117)A_N,     A_G=-(27/117)A_N.

| N | A_N in V_nonlocal=A_N/delta^4+bounded remainder |
|---:|---:|
| 2 | -0.2352941995 |
| 3 | -0.5319145520 |
| 4 | -0.8535520747 |
| 8 | -2.2248544733 |

These coefficients are dimensionless in the stated normalization; no measured physical length is being supplied. N=1 has A_1=0 and is outside this collapse theorem. Its original angular determinant nevertheless selects the symmetric pi vacuum.

Fixing the sum of branch lengths does not repair the global problem when individual lengths remain free. For unequal branches, let delta_1 shrink while all others remain bounded away from zero, adjusting another length to preserve their sum. The exact terminal factor becomes log(1+t exp(-2p delta_1)), and

    V_nonlocal=117 Li_5(-t)/(32pi^2 delta_1^4)+bounded terms.

Li_5(-t)<0 for N>=2. This is an individual-branch collapse at fixed total branch length. A universal bulk vacuum term is constant along that path.

This is a conclusion about the defined continuum theory over a domain admitting arbitrarily short branches. It is not a prediction of what happens beyond a physical ultraviolet cutoff. A resolved junction, restored heavy fields or a lower bound on admissible geometry can change that domain or energy. They must be derived and included; imposing a cutoff alone is not a calculation of a stabilized length. The global collapse statement by itself also does not exclude a metastable finite-length extremum.

## 5. Equal lengths are generally a saddle, even before global collapse matters

There is an independent local result. Perturb identical branches by

    delta_j=delta+e eta_j,       sum_j eta_j=0.

This direction preserves total branch length exactly. A branch-permutation symmetry makes its first variation vanish at equal lengths but does not forbid the perturbation.

Set S=sinh(pT), C=cosh(pT), h=tanh(p delta), z=Nh and

    D=(1-x)(S+NhC)^2+x(C+NhS)^2.

The fermion second variation per pair is

    d_e^2 log D_full=2p^2 sech^2(p delta) f_F sum_j eta_j^2,
    f_F=[(1-x)(S+NhC)(S+(N-2)hC)
          +x(C+NhS)(C+(N-2)hS)]/D,
    f_F>=(N-2)/N.

For the twelve gauge overlap channels, with eigenvalues lambda_a,

    alpha_a=1+csch^2(pT)(1-lambda_a), beta=coth(pT),
    f_G,a=[alpha_a+(N-2)h beta]/[alpha_a+Nh beta],
    0<f_G,a<=1.

The total shape second variation is therefore

    d_e^2 V_nonlocal=(sum_j eta_j^2) integral dp p^5 sech^2(p delta)
            [-(12/pi^2)f_F+(3/(16pi^2))sum_a f_G,a].

Using integral_0^infinity dv v^5 sech^2(v)=225 zeta(5)/32 gives the exact bound

    d_e^2 V_nonlocal <=
       225(96-39N)zeta(5)/(128N pi^2 delta^6) sum_j eta_j^2 <0,
       for every N>=3 and every theta.

For N=2 at theta=0, all gauge factors equal f_F=S/(S+2hC); the net coefficient is strictly negative. At theta=pi the fermion factor C/(C+2hS) is at least the gauge factor S/(S+2hC), so the same negative conclusion holds.

Thus **no equal-length N>=3 configuration can be a local minimum in the admitted branch-shape directions**, regardless of the Wilson angle. The N=2 symmetric endpoints likewise fail that local test at every branch length. This note does not prove the corresponding all-angle statement for N=2, nor exclude every unequal-length metastable configuration.

Linear branch vacuum densities and fixed tensions have zero shape Hessian and cannot remove this result. A hard equality constraint would remove the direction from the model; it is an extra geometric assumption, not stabilization by permutation symmetry. New shape-dependent fields or geometric operators could instead supply a positive restoring Hessian.

## 6. A concrete false minimum from restricting the length ansatz

The original registered diagnostic set had no endpoint with both positive angular curvature and positive common-length curvature. That finite observation is not an all-length theorem. At N=2, theta=0 the exact large-delta energy has the correction

    V_nonlocal=V_infinity+117 zeta(5)/(512pi^2 delta^4)+O(T/delta^5).

Its positive coefficient permits positive common-length curvature sufficiently far out. The first relative curvature correction is -48T/delta, so that asymptotic regime starts slowly. There is also an exact bound, independent of the asymptotic expansion:

    V_delta_delta(theta=0)>=585 zeta(5)/(8pi^2)
        [(delta+T/N)^(-6)-(15/16)(N-1)delta^(-6)].

For N=2 its right side is positive at delta/T=64 and beyond; (129/128)^6<16/15 suffices. This follows from the exact reflection inequality R_G(p)>=exp(-2pT/N), proved in the gauge audit. Positive curvature along the common-length line therefore is possible even though the full shape test remains negative.

A separately registered check used T=1.25, N=2, delta/T=128 and theta=0. Its results are

| Quantity | Value |
|---|---:|
| V_delta | -6.3301425354e-13 |
| V_delta_delta along the common-length line | +1.8035083011e-14 |
| Angular curvature V_theta_theta | +0.07468608713 |
| Shape curvature per sum eta_j^2 | -5.1059721633e-15 |

The coefficient epsilon_G=-V_delta/2=3.1650712677e-13 would make that one point stationary in the common-length direction. This is an **inverse stationarity diagnostic**, not a physical determination of epsilon_G. If it were assigned, the common-length/angle restriction would appear stable, while the admitted perturbation (eta_1,eta_2)=(1,-1) has negative second variation -1.0211944327e-14. The complete fixed-T configuration is a saddle. No T tadpole or gravitational equation has been solved.

This example shows why matching a length-force coefficient and checking only the symmetric length ansatz would be insufficient even if both restricted curvatures were positive.

## 7. Numerical verification and scope

The [original registration](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_REGISTRATION.md) preceded the evaluations. Its [result](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_RESULT.json) passed **317/317 checks**, including:

- 60 fixed off-shell energy/force/curvature backgrounds; these are not 60 stationary vacua.
- 27 checks of the short-length coefficient and 54 complete normalized determinant comparisons, with maximum log discrepancy 3.55e-14.
- 18 direct adaptive absolute-energy comparisons, maximum difference 1.40e-12, also recovering the previously computed relative angular potential.
- Independent common-length and unequal-branch finite differences. Maximum dimensionless errors were 5.90e-11 for the force, 1.23e-9 for common-length curvature and 4.05e-6 for shape curvature, within the preregistered tolerances.

The [long-cap registration](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_LONG_CAP_REGISTRATION.md) and [separate result](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_LONG_CAP.json) preserve the additional point. All three derivative checks passed against independent adaptive integrals and order-96/order-192 quadrature. Neither run produced integration warnings. The global collapse and shape statements are analytic theorems; finite samples are validation, not their proof. The [independent review](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_REVIEW.md) found no blocking normalization, cap, derivative or scope error. The [run log](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_RUN_LOG.md) records execution and provenance.

## 8. What the next physical completion must supply

Unit transmission can be fixed by the explicit metric-compatible incidence principle. Within that restriction, choosing finite local vacuum densities cannot stabilize the retained continuum module. The next construction has two quantitative obligations:

1. Its resolved short-distance spectrum or admissible geometry must remove the negative delta^-4 descent, including individual-branch collapse if branch shapes are free.
2. Its geometric action and matched fields must provide a positive shape contribution large enough to overcome the displayed negative Hessian. A total-volume constraint or common bulk density alone does not do so.

For example, in the two-branch equal-collapse limit, a compensating leading contribution would have to cancel at least 0.2352941995/delta^4 before subleading terms could determine a stable length. This is a necessary asymptotic requirement within an expansion of the same order, not a stabilizing coefficient that has been fitted or derived. A stronger positive short-distance term, or a physically justified change of domain, would have to be evaluated in its own completed action.

The missing input is therefore no longer merely a value for epsilon_G. It is a resolved common parent with a complete field inventory, incidence map, positive geometric dynamics and matched local terms. Stable electroweak breaking and a new unavoidable observable relation remain unestablished.
