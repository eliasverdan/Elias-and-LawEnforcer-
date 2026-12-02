# Charged-fermion and complete minimal electroweak Wilson vacuum response

8 September 2026. Successor to [the charged fermion photon determinant](PHOTON_FERMION_MATCHING_2026-09-08.md) and [the charged gauge photon determinant](PHOTON_GAUGE_MATCHING_2026-09-08.md). Same selected S2 action, physical v2 fermion continuation, positive sigma form, and declared conditional reference theta*=1. Frozen arrays and old outputs are unchanged.

**[COND/THM] Result.** The actual charged fermion towers give a UV-finite Wilson-relative one-loop vacuum energy and a nonzero angular tadpole. The analogous minimal gauge/sigma/ghost calculation now includes all eighteen real electroweak components, including electrically neutral massive towers absent from the photon calculation. These are calculable contributions to the coupled vacuum equations. They do not determine finite local potential matching, the selector contribution to the off-shell gauge tadpole, the neutral Real/Pfaffian determinant, or the complete finite-torus vacuum.

## 1. Inputs, frame and physical counting

Keep the previous conditional theta*=1, b=1, theta_ref=pi/2 and L0 units. The accepted charged lepton and up/down quark configurations are unchanged: three families occur inside each characteristic determinant, and the colour multiplicities are (1,3,3). **Vacuum weights are not the photon weights (1,4/3,1/3).** The self-adjoint signed fermion spectrum pairs +/-m; each pair supplies one complex four-dimensional Dirac species, whose vacuum determinant has weight -2 per log(p_E²+m_E²).

The gauge contribution uses the actual nonzero paired A0=d†d and A1=dd† spectra in background Feynman gauge. Four real vector components, one paired real Goldstone and a complex ghost give 4/2+1/2-1=3/2 per real massive gauge eigenmode. Thus a charged complex pair has weight 3. The unpaired Wilson/sigma cohomological scalar modes are not counted by this formula. In the minimal operator their massless, fixed-dimensional background-independent factors cancel from the angular ratio; their physical selector/mixed Hessians and derivatives remain separate. The massless photon likewise contributes the same factor at both generic angles and cancels. No massless mode is divided out of a determinant at a positive integration momentum.

All results here use the previously declared zero-temperature local R4 prescription, equivalently the zero spatial Poisson image in the large-base limit. They do not replace the finite spatial T³. The latter requires the remaining base images and their period derivatives, as explicitly retained in [the complete conditional messenger Casimir calculation](NEUTRAL_VACUUM_COMPLETION_2026-09-08.md).

The Einstein/Jordan conversion is p_J=sqrt(b) p_E. Physical bulk masses, endpoint K, bridges, gauge densities and sigma B remain fixed while the interval lengths become bL0/4 and bL0. Consequently changing integration variable from p_E to the dimensionless p=p_J L0 gives the prefactor b^-2 L0^-4. No bulk mass is artificially replaced by m/b.

## 2. Exact complete-tower determinant formulas

Let F_s(p;theta,b) be the unreduced 24 by 24 physical fermion characteristic determinant in the prior note, evaluated at lambda=i p. Define

    R_f,s(p;theta,b)=log |F_s(p;theta,b)/F_s(p;theta_ref,b)|.

This is the high-momentum-normalized angular ratio, not the individually zero-momentum-normalized product used for photon momentum subtraction. Subtracting the two individually normalized products without restoring their zero-point ratio would introduce a spurious nondecaying constant and an incorrect quartically divergent angular energy.

For the gauge calculation let R be the eighteen-by-fourteen allowed junction frame from the actual short SU(2)L+SU(2)R+X and long Spin(4)+X supports. Let U_theta be the identity on the short seven components and the actual long adjoint Wilson rotation on the long eleven. The far frame is F_theta=U_theta R. In the physical density metric, set

    C(p)=diag[rho_s p coth(p b/4), rho_l p coth(p b)],
    S(p)=diag[rho_s p csch(p b/4), rho_l p csch(p b)].

Here each block is repeated over its actual components. In particular the short X density is 8/3, not the value 4 used by the charged components. B is the already derived positive physical fourteen-dimensional sigma junction form. The full real endpoint matrix is

    H_EW(p;theta,b) = [[B+R^T C R, -R^T S F_theta],
                       [-F_theta^T S R, F_theta^T C F_theta]].       (1)

It has dimension 28. For p>0 it is positive. Dirichlet interval determinants multiply this endpoint determinant, but are independent of theta and cancel in the ratio. Thus

    R_EW=log det H_EW(theta)-log det H_EW(theta_ref)                  (2)

is the exact angular determinant of all eighteen real minimal electroweak bulk components; it is not a 28-mode approximation. The old eight-complex-dimensional charged matrix gives R_ch. The electrically neutral real determinant is R_neut=R_EW-2R_ch. This identity checks the distinction between real and complex counting. Short SU(4) leptoquarks and colour octets are independent of this Spin(5) Wilson angle and cancel from this angular comparison; they have not been set to zero in the absolute vacuum energy.

With d^4p_E/(2pi)^4=p_E³dp_E/(8pi²), the resulting energies are

    Delta V_f = -1/(4pi² b² L0⁴) sum_s N_c,s integral_0^infinity dp p³ R_f,s,
    Delta V_g,min = 3/(16pi² b² L0⁴) integral_0^infinity dp p³ R_EW.  (3)

The latter is the nonzero paired minimal gauge/sigma/ghost block, not a complete off-shell gauge effective potential. General determinant/heat-kernel boundary bookkeeping can be compared with [Vassilevich's primary review](https://arxiv.org/abs/hep-th/0306138); all spin, endpoint and S2-specific factors in (1)-(3) are derived above rather than imported from another compactification.

## 3. Convergence and a quantified gauge tail

At generic angles the charged fermion spectrum has a positive gap. The photon zero factor in the full gauge matrix cancels between the two angles. Consequently p³ R and its target angular derivatives are integrable at p=0. All other local bulk/endpoint data are unchanged by transporting the far Wilson frame. Angle sensitivity must propagate to the long far endpoint and return. The exact constant-mass first-order transfer splits into growing/decaying pieces with exponents +/-b sqrt(p²+M_a²). Its boundary coefficients are rational/algebraic functions of p. Factoring the angle-independent growing contribution gives an angular ratio tending to one exponentially, up to polynomial prefactors, locally uniformly in the positive gapped parameter chart. This proves convergence of (3) and permits fixed finite b/theta derivatives under the integrals. The physical v2 continuation is essential to that positive-spectrum statement.

There is an explicit bound for the minimal gauge integral. Integrate out the short graph at the long junction at p>0. The resulting long Robin form is positive. In density-normalized coordinates its reflection is (pI-K_eff)(pI+K_eff)^-1 and has norm at most one. The far ND reflection is orthogonal. The only angular part therefore has the form det[I-exp(-2bp) R_near R_far(theta)], with eleven long real components. Its two-angle logarithm obeys

    |R_EW(p)| <= 22 exp(-2bp)/(1-exp(-2bp)).                        (4)

Forbidden near Dirichlet directions contribute reflection -1 and obey the same estimate. This also covers angle-independent long directions conservatively. With a=2b, the energy beyond p=P is bounded by

    3/(16pi² b² L0⁴) * 22/(1-exp(-aP))
       * exp(-aP) [P³/a+3P²/a²+6P/a³+6/a⁴].                      (5)

At b=1,P=18 this is below 4e-13 L0^-4. It bounds the omitted exact gauge integral, not floating arithmetic or differentiated tails. The fermion exponential convergence proof does not in this artifact provide an evaluated uniform numerical tail constant. Its integration cutoff changes and 40-digit high-momentum anchors are explicitly numerical diagnostics, not certified tail bounds. The exact determinant retains every graph mode regardless of the separate Euclidean integration cutoff.

## 4. Calculated energy and parameter response

The new [checker](CHARGED_VACUUM_COMPLETION_2026-09-08_CHECKS.py) and [result](CHARGED_VACUUM_COMPLETION_2026-09-08_RESULT.json) use segmented Gauss-Legendre quadrature with orders 24,48,96 and integration endpoints 18 and 22. Printed values below are ordinary approximations, deliberately shorter than the recorded raw digits.

| Contribution | L0⁴ Delta V(1,pi/2) | L0⁴ partial_theta Delta V at theta=1 |
|---|---:|---:|
| Charged lepton, all families | -0.007946094 | +0.01206341 |
| Up quark, one colour, all families | -0.007897536 | +0.01199233 |
| Down quark, one colour, all families | -0.007956320 | +0.01207809 |
| All charged fermions, with colour | -0.05550766 | +0.08427467 |
| Minimal charged gauge pairs | -0.006916903 | +0.02181543 |
| Minimal neutral electroweak gauge sector | -0.003938055 | +0.01246078 |
| All minimal electroweak paired gauge sector | -0.01085496 | +0.03427621 |
| Sum of these retained terms | -0.06636262 | +0.1185509 |

**The fermion angular derivative is an actual contribution to the fixed-action loop tadpole.** The reference angle is held fixed under this derivative, and the fermion Hessian is defined off shell without the bosonic selector. In contrast, the gauge derivative in the table is only the minimal paired block derivative. [The scalar-photon completion](SCALAR_PHOTON_COMPLETION_2026-09-08.md) derives the additional fixed-action selector insertion. It must be included, together with unpaired physical scalar Hessians, before calling the gauge number a full angular tadpole.

For the relative radius derivative, varying b at both angles with fixed physical parameters gives

    L0⁴ partial_b Delta V_f                 approximately +0.2710566,
    L0⁴ partial_b Delta V_g,min             approximately +0.0685538,
    L0⁴ partial_b Delta V_retained          approximately +0.3396104. (6)

These are differences V_b(theta=1,b)-V_b(theta_ref,b). They are **not** absolute radion tadpoles; the common radius-dependent vacuum contribution is not determined by an angular subtraction. Moreover Delta V(theta_ref,b)=0 is a definition of this contribution, not a physical vanishing-vacuum-energy condition at theta_ref.

The 48/96 energy changes are below 1.5e-12 per listed sector. The 18-to-22 energy changes are below 1.4e-11 in the fermion sectors; values near the binary64 high-momentum cancellation floor are separately checked at forty digits. Symmetric steps .002,.001,.0005 show derivative convergence; the radius sum's raw digits still contain the expected finite-step truncation error. These checks do not certify the exact decimal Card entries or supply a complete EFT error estimate.

## 5. Consequence for stationarity and precise remaining requirements

The tree selector is kappa L0^-4(cos(theta)-cos(theta*))² at b=1, so its reference angular Hessian is 2 kappa L0^-4 sin²(theta*). The newly computed charged-fermion tadpole is nonzero there. Isolating only this contribution, the formal first-order displacement is

    delta theta_f = -[L0⁴ V_f,theta]/[2 kappa sin²(theta*)].         (7)

Alternatively keeping the original target stationary requires an opposite finite angular tadpole from matching or other sectors. Equation (7) is an isolated implicit-function contribution, not an observed Higgs vacuum or a completed radiative minimum. Kappa is still the selected positive input; no value has been chosen to fit an outcome. The positive minimal gauge derivative cannot be silently added to (7) without its selector term.

Allowed base-local potential matching functions can change the relative energy and angular tadpole. Our subtraction prescription isolates the actual determinant contribution but does not select those functions. The remaining neutral Real/Pfaffian fermions, physical Wilson/coefficient/radion/PQ/metric Hessians, mixed Schur factors, finite-torus images and state/contour data are required for the complete coupled vacuum and stress. The scalar-photon and finite matching work specify additional requirements independently; the photon F² calibration does not fix any of these zero-field potential data.
