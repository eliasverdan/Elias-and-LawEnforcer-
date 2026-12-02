# Independent review of the absolute branched vacuum calculation

9 September 2026. Read-only review of the implementation, saved results and main report, supplemented by independent analytic gauge, asymptotic and Hessian derivations. The numerical suites were not rerun. No historical result was edited.

**Assessment: pass within the stated fixed-background continuum scope.** No normalization, missing-cap, force or Hessian bug was found. The main report correctly distinguishes an absolute Casimir calculation from finite local vacuum matching, a common-length test from the full branch-shape space, and the mathematical continuum limit from an unspecified ultraviolet completion. The negative collapse and shape conclusions follow from analytic inequalities, not from the finite diagnostic grid.

## 1. Material reviewed

The review covered the [main report](BRANCHED_ABSOLUTE_VACUUM_2026-09-09.md), [MODEL.py](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_MODEL.py), [CHECKS.py](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_CHECKS.py), its [saved result](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_RESULT.json), the [fermion derivation](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_FERMIONS.md), and the independently derived [gauge supplement](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_GAUGE.md). The separately registered [LONG_CAP.py](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_LONG_CAP.py) and [LONG_CAP.json](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_LONG_CAP.json) were inspected as well.

The saved primary result contains exactly 317 passing checks, zero failures and zero adaptive-integration warnings. Its datasets contain 60 off-shell backgrounds, 27 short-length coefficient points, 54 absolute normalized determinant points and 18 direct absolute-integration anchors. The reported maximum discrepancies agree with the saved data:

| Comparison | Maximum discrepancy |
|---|---:|
| Absolute determinant normalization | 3.55e-14 |
| Direct absolute energy | 1.40e-12 |
| Dimensionless first common-length derivative | 5.89e-11 |
| Dimensionless second common-length derivative | 1.22e-9 |
| Dimensionless unequal-length shape finite difference | 4.04e-6 |

The derivative errors use the registration's powers of delta and its absolute/relative normalization; they are not all raw dimensionful errors. The shape error is within its declared 2e-4 tolerance. These comparisons validate the transcription and numerical procedure. They are not a classification of every stationary geometry.

## 2. Full characteristic, normalization and multiplicity

Independent gluing of the actual gauge core, root and N leaf values gives, apart from fixed local measure factors,

    D_G,raw = p^8 sinh(pT)^4 cosh(pT)^9
       [sinh(pT)cosh(p delta)+N cosh(pT)sinh(p delta)]^12
       cosh(p delta)^[12(N-1)] times the angular factors.

The factors encode all 25 core gauge directions, all 12N branch directions, their leaf caps and the coupled root. Its high-frequency exponential is exp[p(25T+12N delta)]. The root/vertex constant is (N+1)^12 2^(-25-12N), in the specified cap convention. Thus the MODEL's normalized full gauge logarithm and its separated branch contribution retain precisely the terms required to vary a length.

The degree-zero/degree-one index remains eight. The full gauge expression before local subtraction is

    (3/2)log Det(p^2+A0)-4log(p^2).

The second term is geometry independent at fixed topology and supplies no branch force. After a consistent local subtraction the gauge measure is 3p^3/(16pi^2) times the normalized logarithm. There is no extra sigma factor or second normal-field copy.

The full internal-pair fermion characteristic has the factor cosh(p delta)^[2(N-1)] and the appropriate coupled quadratic factor. Its angular multiplicity is 24 pairs, with coefficient -6/pi^2. Branch states are already inside each complete characteristic, so multiplying that count by N would double count them. The MODEL uses the correct coefficient.

The branch-only coefficient is split correctly: if A_N is the total coefficient, its fermion part is (144/117)A_N and its gauge part is -(27/117)A_N. Their sum is A_N. The implementation does not use an angular ratio as an absolute length energy, nor treat a loop-localized threshold as a tree gauge branch load.

## 3. Force, curvature and shape implementation

The MODEL's reflection coordinate w=q(z-1)/(z+1) is the negative of q times the reflection coordinate used in the fermion note. Its characteristic is consequently 1+2(1-2x)w+w^2, consistently throughout the code. This sign convention is not a discrepancy.

At fixed p,T, the derivatives of w, the first and second derivatives of F_W=(q-w)/[(1-q)(1+w)], and the chain rule for the fermion/gauge logarithms all agree with the analytic expressions. The separated A_N/delta^4 term contributes exactly -4A_N/delta^5 to the force and 20A_N/delta^6 to common-length curvature. It is differentiated rather than silently omitted.

The remainder integral is evaluated on the core momentum scale, with both p and its p^3 dp measure rescaled. The shape integral instead uses v=p delta and includes the required delta^-6 factor. This avoids losing short-branch shape modes above a fixed core cutoff. The finite-difference shape comparison varies two lengths oppositely; dividing its directional second derivative by sum eta_j^2=2 is correct.

The long-cap adaptive check first constructs the derivative kernel at fixed physical p, then changes integration variable to v=p delta. It does not incorrectly differentiate that change of integration variable a second time. Its separate analytic branch derivative is added exactly once. All three saved long-cap comparisons pass, with no integration warnings.

## 4. Independent asymptotic and shape checks

The short-branch gauge logarithm contains twelve copies of

    log[1-r exp(-2v)]+(N-1)log[1+exp(-2v)],
    r=(N-1)/(N+1).

Combining its physical weight with the two corresponding fermion factors per pair gives

    A_N=117/(32pi^2)
        [Li_5(r)-(15/16)(N-1)zeta(5)].

For N>=2, Li_5(r)<=r zeta(5)<(15/16)(N-1)zeta(5), so A_N is strictly negative. Core interaction terms remain bounded on the T^-4 scale. The leading collapse therefore is uniform in angle. This check includes the root's coupling to the effectively semi-infinite core; treating the branches as N isolated intervals would give a different coefficient.

The individual-branch fixed-total-length claim is also correct. If one length shrinks while the others stay bounded away from zero, the high-momentum normalized terminal factor is 1+r exp(-2p delta_1). The full total coefficient becomes

    117 Li_5(-r)/(32pi^2 delta_1^4)<0.

Another branch can absorb the removed length while remaining finite, so fixing the sum of branch lengths does not remove this path. Finite uniform vacuum density is constant on it, and the remaining fixed-length interaction terms are bounded.

For equal lengths, the gauge channel shape factor is

    f_G,a=[alpha_a+(N-2)t beta]/[alpha_a+Nt beta],

with alpha_a>=1, beta>0 and t=tanh(p delta). Hence 0<f_G,a<=1 for N>=2. The complete fermion cap gives f_F>=(N-2)/N. The physical coefficients therefore imply

    V_shape'' <=
      225(96-39N)zeta(5)/(128Npi^2 delta^6) sum eta_j^2<0

for every N>=3 and every angle. For N=2 at theta=0, f_F=f_G=1/[1+2t coth(pT)], yielding the strictly negative coefficient -39f_G/(4pi^2). At theta=pi the fermion factor is at least this gauge factor, so negativity persists. The main report correctly does not extend this last argument to all interior N=2 angles or all unequal-length configurations.

## 5. The positive long-cap common-length curvature is consistent

At theta=0 the exact total length-dependent interaction reduces to

    Delta V=-39/(4pi^2) integral dp p^3
       {(N-1)log(1+b)+log[1-b R_G(p)]},
    b=exp(-2p delta),
    R_G(p)=[N-tanh(pT)]/[N+tanh(pT)].

For N=2 its leading large-length coefficient is +117zeta(5)/(512pi^2 delta^4). The approach is slow: the first relative curvature correction is -48T/delta. Thus a negative common-length curvature at delta/T=16 is fully compatible with the asymptotic sign.

A rigorous finite-length check follows from

    R_G(p)>=exp(-2pT/N).

Indeed d/du artanh[tanh(u)/N]<=1/N. Differentiating the exact interaction twice and using monotonicity of q/(1-q)^2 gives

    V_delta,delta(theta=0)
      >=585zeta(5)/(8pi^2)
        [(delta+T/N)^-6-(15/16)(N-1)delta^-6].

For N=2 this bound is already positive at delta/T=64. Positive common-length curvature at the registered ratio 128 therefore has an independent analytic basis and is not inferred solely from a tiny numerical difference.

At T=1.25, N=2, delta/T=128, theta=0 the saved order-192 values are

    V_delta=-6.3301425354e-13,
    V_delta,delta=+1.8035083011e-14,
    V_theta,theta=+0.07468608713,
    shape coefficient per sum eta_j^2=-5.1059721633e-15.

The stated inverse value epsilon_G=-V_delta/2 makes the equal-length point stationary at fixed T. It is a diagnostic matching requirement, not a coefficient derived by the calculation. By permutation symmetry it also cancels each individual length force there, but it adds no shape stiffness. The direction (1,-1) has twice the reported shape coefficient and remains negative. Endpoint symmetry makes the mixed angle/common-length derivative vanish. Thus the restricted positive curvatures genuinely coexist with a saddle in the admitted fixed-T configuration space; the report does not conceal this distinction.

## 6. Scope of the physical conclusion

The finite subtraction leaves independent flat-edge vacuum densities and vertex tensions. They shift common-length forces but have zero shape Hessian, and cannot cancel the negative inverse-fourth-power short-length energy. The exact results therefore obstruct a finite global minimum in the stated continuum domain, and obstruct the specified equal-length local minima even after those finite local terms are included.

The conclusions do not supply an Einstein-frame radion potential, a kinetic metric for geometric moduli, a T stationarity equation, a microscopic lower length cutoff, or the spectrum of a resolved H-to-G junction. Negative second variation here is an energy-lowering admitted configuration direction; it is not an independently computed radion pole mass. Additional nonlinear geometric terms or new short-distance fields can change the result and must be matched in a new action.

The report also correctly identifies isometric polarized incidence as an explicit domain principle rather than a consequence of gauge symmetry, abstract Hodge factorization or permutation symmetry alone. A hard equal-length condition would remove the tested shape coordinates and would be additional model input. The main scientific outcome is therefore an explicit negative test of the complete minimal branched module, not a positive stabilized vacuum or an empirical mass/coupling prediction.
