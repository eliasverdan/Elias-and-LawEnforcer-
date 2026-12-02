# Photon quantum matching and coupled vacuum: reviewed results

8 September 2026. This continues the next priority identified in [the preceding results](PHYSICAL_QUANTUM_NEXT_RESULTS_2026-09-08.md). The selected S2 action, fields, physical boundary rows, accepted unfitted quark target and frozen inputs are retained. No observed parameter is fitted and no numbered gate is opened.

## 1. What is now calculated

The [gauge calculation](PHOTON_GAUGE_MATCHING_2026-09-08.md) and [fermion calculation](PHOTON_FERMION_MATCHING_2026-09-08.md) supply the complete minimally charged one-loop photon two-point contribution at a declared stationary reference. All interval towers are retained through exact finite-dimensional characteristic/Dirichlet-to-Neumann determinants. These finite matrices encode the entire interval boundary problem; they are not finite-mode replacements.

The new conditional input is theta*=1, w*=cos(1), with b=1. L0 supplies units; no laboratory scale is inferred. The calculation uses the local R4/zero-base-image prescription, background Feynman gauge for the charged vector sector, and momentum subtraction at zero. It includes charged leptons, up/down quarks with actual target overrides and colour multiplicities, all charged gauge towers, physical sigma partners and ghosts. It does not include mixed gravitational/PQ-character graphs, complete finite-volume response, independent finite matching coefficients or higher-loop restoration of the quantum gauge identities.

Write Z_gamma(Q_E²) for the inverse photon coupling coefficient in the fixed charge convention. The [assembly script](PHOTON_MATCHING_ASSEMBLY_2026-09-08.py) reads the checked component results and writes [the combined response](PHOTON_MATCHING_ASSEMBLY_2026-09-08.json):

| Q_E L0 | Charged gauge contribution | Charged fermion contribution | Sum, Z(Q_E²)-Z(0) |
|---|---:|---:|---:|
| 0.01 | +0.000005669 | -0.025312245 | -0.025306576 |
| 0.1 | +0.000564132 | -0.239182681 | -0.238618549 |
| 0.5 | +0.012729519 | -0.461171336 | -0.448441817 |
| 1 | +0.040949680 | -0.575855360 | -0.534905681 |

The complete low-momentum slope is approximately -362.271880853 L0². The reference has small charged masses in these units, so that slope must not be extrapolated to Q_E L0=.1. The fixed-physical-parameter radius derivative of the subtracted response at Q_E L0=.1 is approximately -0.13181518, with central-step comparison recorded separately. None of these numbers identifies observed masses or a measured photon vertex.

The continuum arguments establish spectral convergence and exact determinant representations. Matrix arithmetic, numerical differentiation and Feynman integration are ordinary floating/multiprecision calculations with convergence diagnostics, not directed error certificates. In particular a spectral-tail theorem is not a bound on every numerical rounding error or on omitted physical interactions.

## 2. Two exact threshold formulas, with a consequential limitation

For the minimal gauge/sigma block, the complex charged junction form has rank three in four dimensions. The long far projection lifts its remaining direction by sin²theta. Thus the full relative zero-momentum gauge coefficient is

    Delta Z_g(theta,theta_ref)=7/(16pi²) log[sin²theta/sin²theta_ref].

For the actual charged fermions, zero-momentum block elimination gives one sin(theta/2) per six family/component source directions in each charge sector. Physical spin/colour counting gives

    Delta Z_f(theta,theta_ref)=-4/(3pi²) log[sin(theta/2)/sin(theta_ref/2)].

At theta=1 versus pi/2 their minimal sum is approximately +0.0371945860. Their relative angular radius derivative vanishes, with physical masses and K held fixed; this does not say the individual thresholds or finite-momentum response are radius independent.

These formulas do **not** determine the full photon-Wilson vertex of one fixed action. Away from the stationary target, the primitive Wilson selector contributes to the charged Hessian. Along a transverse charged variation epsilon, w=cos(sqrt(theta²+epsilon²)) gives a nonzero off-shell second derivative of the selector. It vanishes at its target but its theta derivative there does not. The full fixed-action soft-scalar calculation must retain that insertion, field/kinetic mixing and counterterms. The minimal relative angular comparison cannot silently replace it.

The required absolute photon correction at b=1 remains approximately +5.23831166. A finite momentum difference removes, rather than determines, the local F² matching constant. Neither the response table nor the relative angular value can be compared to that required constant as a full exclusion or successful fit. Finite higher-derivative photon operators can additionally change analytic momentum terms; their values remain matching choices in a complete EFT.

## 3. Physical continuation checked against the existing correction

The fermion calculation derives its Euclidean rows directly from the current self-adjoint operator and source equation, retaining lambda=ip in both transfer and endpoint/bridge rows. A bare call to the original uncorrected charged engine has a negative log mass-product difference at positive p and cannot represent the physical positive Euclidean spectrum. Crucially, the earlier adopted **v2 boundary-sign convention already repairs this**: installing that convention makes the old implementation agree with the new action-derived determinant across every selected charge sector and tested momentum.

This is an independent verification and safe implementation of the existing correction, not discovery of a new failure in the adopted v2 programme. Original raw-engine or untransformed coloured-diagnostic numbers are not automatically physical S2 outputs; v2-installed consumers are not invalidated. The new [fermion review](PHOTON_FERMION_MATCHING_2026-09-08_REVIEW.md) records the exact continuation and the clarified dependency scope. Classical action/domain and local-existence results are not retracted.

## 4. A calculated vacuum contribution and the missing pressure equations

The [vacuum calculation](PHOTON_VACUUM_MATCHING_2026-09-08.md) integrates the existing electromagnetically neutral complex messenger conditionally, after shifting by its natural sourced profile once. The complementary radion/PQ/metric Schur determinant remains separate, so the messenger is not counted twice. Its Einstein masses are m²/b+(npi)²/(L0²b³).

The UV-finite positive-graph-winding part gives, at the old mL0=2,b=1:

    L0⁴ V_Q,gw^0 = -0.000900402474759582,
    L0⁴ partial_b V_Q,gw^0 = +0.00773175285265308.

The superscript zero denotes the zero base image. This tadpole is strictly positive for every b>0 in the named component. It therefore cannot supply the negative force needed to repair the old tree b>1 stationarity failure. It produces no direct photon F² threshold, since the conditional Q determinant has no electromagnetic charge. This is an actual loop demonstration that photon normalization and vacuum stationarity are independent requirements.

On the finite T³ example P_i=2pi L0, the same positive-graph-winding component including all base images is approximately -0.000900413700800685 L0^-4. An analytic image-tail bound is 1.245e-19 L0^-4, separately from arithmetic errors. Its derivatives with respect to all finite P_i are strictly positive.

The local two-derivative covariant vacuum equations are F R=4U and U_,a-R F_,a/2=0. At a static flat finite torus the lapse and scale variations instead require U_T=0 and P_i partial_{P_i}U_T=0, as well as scalar stationarity. Canceling only an energy density with a cosmological coefficient leaves the computed period-dependent pressure. Other sectors may cancel it, or spacetime may evolve; this is not a no-go for the complete model. It is a proof that the proposed coupled fit must include stress, not only an effective-potential value and radius tadpole.

## 5. Evidence, preserved inputs and next calculation

Independent reviews accepted [the charged gauge calculation](PHOTON_GAUGE_MATCHING_2026-09-08_REVIEW.md), [the fermion calculation](PHOTON_FERMION_MATCHING_2026-09-08_REVIEW.md) and [the vacuum contribution](PHOTON_VACUUM_MATCHING_2026-09-08_REVIEW.md). The gauge author checker has 13 controls and its independent checker has 26, including convergence of a separate real-coordinate finite-element determinant. The fermion checker includes the v2-equivalence controls, while the independent review derives its continuation directly. The vacuum checker has 13 exact/numerical controls. Counts are finite evidence, distinct from the written continuum arguments.

Reproduce with Python 3.11, NumPy, SymPy and mpmath from the workspace:

```powershell
python audits/PHOTON_GAUGE_MATCHING_2026-09-08_CHECKS.py
python audits/PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py
python audits/PHOTON_VACUUM_MATCHING_2026-09-08_CHECKS.py
python audits/PHOTON_MATCHING_ASSEMBLY_2026-09-08.py
```

The next substantive step is the same-action soft-scalar photon insertion, including the selector Hessian and normalized mixed scalar response, together with the charged determinants' vacuum/profile derivatives. The complete finite photon, potential and curvature matching coefficients must then be specified or independently determined before an absolute fit is possible. The auxiliary regulator still needs full physical propagators/contours, quantum gauge-identity restoration and global phase data. Nothing in this calculation establishes a UV completion.

The [successor validation](PHOTON_MATCHING_VALIDATION_2026-09-08.json) and [manuscript build](../paper/MONOLITH_PHOTON_MATCHING_BUILD_2026-09-08.json) record reviewed artifacts, preservation checks and visual inspection. Earlier audits, frozen inputs and build records remain unchanged.
